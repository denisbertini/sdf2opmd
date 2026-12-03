//
// sdf2opmd - convert EPOCH/SDF snapshots to openPMD (ADIOS2 BP5).
//
// Fast-path design:
//   * SDF_C parses each file's metadata exactly once (header + summary ->
//     hash-indexed blocklist), collectively.
//   * Field data is read through Fortran-ordered MPI-IO subarray views
//     (subarray filetype + contiguous buffer read, the monotonic/fast ROMIO
//     path) and turned into C-order chunks by a cache-blocked per-rank
//     transpose.
//   * Buffers are handed to openPMD with ownership (storeChunk of unique_ptr)
//     and flushed in batches: one collective engine flush per field batch and
//     per species, one per file minimum.
//
// Scaling modes:
//   * default: one MPI world converts each file cooperatively (the only mode
//     that splits a single dump across nodes; inter-node cost is the rank
//     transpose exchange).
//   * --shards K: the world is split into K contiguous rank groups that never
//     communicate again; each group converts its own byte-balanced slice of
//     the file list (greedy LPT), i.e. embarrassingly parallel at file
//     granularity inside ONE job step. On clusters whose Slurm refuses to
//     place concurrent per-node job steps (LRZ Orion co-located them all on
//     the batch node), this is the way to get independent per-node workers
//     through the one launcher the cluster does honor: a single srun step.
//
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <iostream>
#include <utility>
#include <vector>

#include <mpi.h>

#include "cli.hpp"
#include "convert.hpp"
#include "mpi.hpp"
#include "sdf_file.hpp"

namespace
{
using namespace sdf2opmd;

int
fail(MPI_Comm comm, std::string const & msg)
{
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    if (rank == 0)
        std::cerr << "sdf2opmd: " << msg << std::endl;
    int flag = 1;
    MPI_Finalized(&flag);
    if (!flag)
        MPI_Abort(MPI_COMM_WORLD, 1); // every shard group must die
    return 1;
}

uintmax_t
fileSize(std::string const & path)
{
    std::error_code ec;
    auto s = std::filesystem::file_size(path, ec);
    return ec ? uintmax_t(0) : s;
}

// Greedy longest-processing-time-first: sort files by size descending and
// give each to the currently least-loaded shard. Byte balance, not file
// count, decides wall time: EPOCH dumps are bimodal (a full dump with
// fields+species is ~10^4x a test-particle-only dump), so count-round-robin
// skew was measured at 2.4x. LPT bounds the heaviest shard at 4/3 of
// optimal for any N and any size mix.
void
assignShards(std::vector<std::string> const & files, int K,
    std::vector<int> & owner)
{
    owner.assign(files.size(), 0);
    std::vector<std::pair<uintmax_t, size_t>> bySize;
    bySize.reserve(files.size());
    for (size_t i = 0; i < files.size(); ++i)
        bySize.push_back({fileSize(files[i]), i});
    std::sort(bySize.begin(), bySize.end(),
        [](auto const & a, auto const & b) { return a.first > b.first; });
    std::vector<uintmax_t> load(K, 0);
    for (auto const & s : bySize)
    {
        size_t g = std::min_element(load.begin(), load.end()) - load.begin();
        owner[s.second] = int(g);
        load[g] += s.first;
    }
}
} // namespace

int
main(int argc, char * * argv)
{
    using namespace sdf2opmd;

    Cli cli;
    try
    {
        cli = Cli::parse(argc, argv);
    }
    catch (std::exception const & e)
    {
        std::cerr << "sdf2opmd: " << e.what() << std::endl;
        return 2;
    }

    MpiScope mpi(argc, &argv);
    // srun pipes stdout: make progress lines visible in the job log
    // immediately, not when a 4 KiB buffer happens to fill
    setvbuf(stdout, nullptr, _IOLBF, 0);
    CommSize const world(MPI_COMM_WORLD);
    MPI_Comm comm = MPI_COMM_WORLD; // -> shard subgroup communicator

    try
    {
        auto const files = cli.resolveFiles();

        // rank 0 checks readability, broadcasts the verdict
        int ok = 1;
        if (world.rank == 0)
        {
            for (auto const & f : files)
            {
                if (!std::filesystem::exists(f))
                {
                    std::cerr << "sdf2opmd: missing file: " << f << std::endl;
                    ok = 0;
                }
            }
        }
        MPI_Bcast(&ok, 1, MPI_INT, 0, MPI_COMM_WORLD);
        if (!ok)
            throw std::runtime_error("input files missing");

        if (cli.info)
        {
            for (auto const & f : files)
            {
                SdfFile file = SdfFile::open(MPI_COMM_WORLD, f);
                auto map = classify(file.blocks());
                printInfo(file, f, map);
            }
            return 0;
        }

        int const K = cli.shards;
        if (K > 1)
        {
            if (world.size % K != 0)
                throw std::runtime_error(
                    "--shards must divide the rank count");
            int const group = world.rank / (world.size / K);
            MPI_Comm_split(MPI_COMM_WORLD, group, world.rank, &comm);
        }
        CommSize const cs(comm);

        // every rank of the world computes the same LPT assignment
        // (resolveFiles is deterministic); rank 0 computes once, all read it
        std::vector<std::string> myFiles;
        if (K == 1)
        {
            myFiles = files;
        }
        else
        {
            std::vector<int> owner(files.size(), 0);
            if (world.rank == 0)
                assignShards(files, K, owner);
            MPI_Bcast(owner.data(), int(owner.size()), MPI_INT, 0,
                MPI_COMM_WORLD);
            int const group = world.rank / (world.size / K);
            uintmax_t bytes = 0;
            for (size_t i = 0; i < files.size(); ++i)
                if (owner[i] == group)
                {
                    myFiles.push_back(files[i]);
                    bytes += fileSize(files[i]);
                }
            if (cs.rank == 0)
                std::printf("sdf2opmd: shard %d: %zu file(s), %.1f GiB\n",
                    group, myFiles.size(), double(bytes) / 1073741824.0);
        }

        auto series = makeSeries(cli, comm);

        Timings timings;
        for (auto const & path : myFiles)
        {
            SdfFile file = SdfFile::open(comm, path);
            if (series.iterations.count(uint64_t(file.step())) != 0)
            {
                if (cs.rank == 0)
                    std::printf(
                        "sdf2opmd: note: skipping %s, iteration %d already "
                        "converted\n",
                        path.c_str(), file.step());
                continue; // SdfFile closes collectively here
            }

            convertFile(series, file, path, cli, timings);
            // file closes here (collective inside SDF_C)
        }

        timings.print(comm);
        if (cs.rank == 0 && !cli.quiet)
            std::printf("done.\n");
    }
    catch (std::exception const & e)
    {
        return fail(comm, e.what());
    }

    return 0;
}
