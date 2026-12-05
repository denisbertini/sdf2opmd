#include "cli.hpp"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>

#include <fnmatch.h>

#include "cxxopts.hpp"

namespace fs = std::filesystem;

namespace sdf2opmd
{
std::vector<std::string>
splitList(std::string const & list, char sep)
{
    std::vector<std::string> out;
    std::stringstream ss(list);
    std::string item;
    while (std::getline(ss, item, sep))
    {
        if (!item.empty())
            out.push_back(item);
    }
    return out;
}

Cli
Cli::parse(int argc, char * * argv)
{
    Cli cli;

    cxxopts::Options opts("sdf2opmd",
        "Convert EPOCH/SDF snapshots to openPMD (ADIOS2 BP5).\n"
        "Reads SDF files with the SDF_C library via collective MPI-IO and\n"
        "writes one openPMD iteration file per input file.");

    // clang-format off
    opts.add_options()
        ("h,help", "print help")
        ("p,dir", "directory with .sdf files",
            cxxopts::value<std::string>(cli.dir))
        ("f,files", "colon-separated .sdf file subset",
            cxxopts::value<std::string>(cli.files))
        ("g,pattern", "glob filter for the --dir scan (e.g. normal_*.sdf)",
            cxxopts::value<std::string>(cli.pattern))
        ("o,outdir", "output directory (default: --dir)",
            cxxopts::value<std::string>(cli.outdir))
        ("n,name", "iteration file pattern (default simData_%04T.bp)",
            cxxopts::value<std::string>(cli.name))
        ("m,fields", "colon-separated SDF field ids (default: all)",
            cxxopts::value<std::string>())
        ("s,species", "colon-separated species names (default: all)",
            cxxopts::value<std::string>())
        ("engine", "adios2 engine JSON config fragment (advanced)",
            cxxopts::value<std::string>(cli.engine))
        ("compress", "lossless Blosc compression of the BP5 data: "
                     "cname[:level] with cname one of blosclz, lz4, lz4hc, "
                     "zlib, zstd and level 0-9 (default 5); requires an "
                     "ADIOS2 build with Blosc2 support",
            cxxopts::value<std::string>(cli.compress))
        ("author", "openPMD author attribute",
            cxxopts::value<std::string>(cli.author))
        ("machine", "openPMD machine attribute",
            cxxopts::value<std::string>(cli.machine))
        ("info", "print SDF block information and exit")
        ("shards", "split into K independent sub-worlds of size/K ranks, "
                   "each converting a byte-balanced (LPT) slice of the "
                   "inputs; no cross-group communication",
            cxxopts::value<int>(cli.shards))
        ("quiet", "reduce output");
    // clang-format on

    auto result = opts.parse(argc, argv);
    if (result.count("help"))
    {
        std::cout << opts.help() << std::endl;
        std::exit(0);
    }
    cli.info = result.count("info") > 0;
    cli.quiet = result.count("quiet") > 0;
    if (cli.shards < 1)
        throw std::runtime_error("--shards must be >= 1");

    if (!cli.compress.empty())
    {
        static std::vector<std::string> const names = {
            "blosclz", "lz4", "lz4hc", "zlib", "zstd"};
        std::string cname = cli.compress;
        std::string level;
        auto const colon = cname.find(':');
        if (colon != std::string::npos)
        {
            level = cname.substr(colon + 1);
            cname.erase(colon);
        }
        if (std::find(names.begin(), names.end(), cname) == names.end())
            throw std::runtime_error("--compress: unknown blosc sub-compressor '"
                + cname + "' (use blosclz, lz4, lz4hc, zlib or zstd)");
        if (!level.empty() && (level.size() != 1 || level[0] < '0' || level[0] > '9'))
            throw std::runtime_error("--compress: level must be a single digit 0-9");
        if (!cli.engine.empty())
            throw std::runtime_error(
                "--compress and --engine are mutually exclusive (fold the "
                "compression into the --engine JSON instead)");
    }

    if (result.count("fields"))
        cli.fields = splitList(result["fields"].as<std::string>());
    if (result.count("species"))
        cli.species = splitList(result["species"].as<std::string>());

    if (cli.dir.empty() && cli.files.empty())
        throw std::runtime_error("nothing to do: give --dir and/or --files");

    // accept both %T and padded %0NdT forms
    bool hasPattern = false;
    for (size_t i = 0; i + 1 < cli.name.size() && !hasPattern; ++i)
    {
        if (cli.name[i] != '%')
            continue;
        size_t j = i + 1;
        while (j + 1 < cli.name.size() && std::isdigit(unsigned(cli.name[j])))
            ++j;
        hasPattern = cli.name[j] == 'T';
    }
    if (!hasPattern)
        throw std::runtime_error("--name must contain a %T iteration pattern");

    return cli;
}

std::vector<std::string>
Cli::resolveFiles() const
{
    std::vector<std::string> out;

    if (!files.empty())
    {
        for (auto & f : splitList(files))
        {
            fs::path p = f;
            if (p.is_relative() && !dir.empty())
                p = fs::path(dir) / f;
            out.push_back(p.string());
        }
    }
    else if (!dir.empty())
    {
        std::error_code ec;
        if (!fs::is_directory(dir, ec))
            throw std::runtime_error("not a directory: " + dir);
        for (auto const & entry : fs::directory_iterator(dir))
        {
            auto const path = entry.path();
            if (path.extension() != ".sdf")
                continue;
            if (!pattern.empty()
                && fnmatch(pattern.c_str(), path.filename().c_str(), 0) != 0)
                continue;
            out.push_back(path.string());
        }
    }

    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());

    if (out.empty())
        throw std::runtime_error("no .sdf files found");

    return out;
}

} // namespace sdf2opmd
