// sdfstats -- MPI-parallel physics invariants of raw EPOCH SDF dumps.
//
// The SDF side of analyze_physics.sh WITHOUT sdfr's one-process,
// whole-file-in-RAM reading: every rank streams each block in chunks through
// the same collective MPI-IO slabs the converter uses, so
//   * memory is O(chunk), independent of file size (17 GB dumps included),
//   * read bandwidth aggregates over the world,
//   * all ranks read identical element ranges in identical order, so the
//     float64 reductions are BIT-IDENTICAL on every rank: rank 0 just emits
//     the JSON; no reduction step, no summation-order ambiguity.
//
// Emitted JSON matches analysis_core.py key-for-key except keys that exact
// streaming cannot provide (p95_gamma, id_unique); compare those sides with
// compare_analysis.py --subset.
//
// usage:
//   srun -n 64 apptainer exec $CONT sdfstats -p DATA_DIR -g '00*.sdf'
//        [-o stats_sdf.json] [--fields ex,ey,...] [--chunk 4000000]
#include "blockmap.hpp"
#include "sdf_file.hpp"

#include <glob.h>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

using namespace sdf2opmd;

namespace
{
struct Args
{
    std::string dir, pattern = "*.sdf", out = "stats_sdf.json";
    std::vector<std::string> fields = {"ex", "ey", "ez", "bx", "by", "bz",
                                       "rho"};
    int64_t chunk = 4000000;
};

std::vector<std::string>
listFiles(Args const & a)
{
    glob_t g;
    std::vector<std::string> out;
    std::string const pat = a.dir + "/" + a.pattern;
    if (glob(pat.c_str(), 0, nullptr, &g) == 0)
        for (size_t i = 0; i < g.gl_pathc; ++i)
            out.emplace_back(g.gl_pathv[i]);
    globfree(&g);
    std::sort(out.begin(), out.end());
    return out;
}

std::string
num(double v)
{
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.17g", v);
    return buf;
}

// ------------------------------------------------------------- dispatch ----
template <typename F>
void
withType(int datatype, F && f) // invokes f.template operator()<T>()
{
    switch (datatype)
    {
    case SDF_DATATYPE_REAL8:
        f.template operator()<double>();
        break;
    case SDF_DATATYPE_REAL4:
        f.template operator()<float>();
        break;
    case SDF_DATATYPE_INTEGER8:
        f.template operator()<int64_t>();
        break;
    case SDF_DATATYPE_INTEGER4:
        f.template operator()<int32_t>();
        break;
    case SDF_DATATYPE_CHARACTER:
    case SDF_DATATYPE_LOGICAL:
        f.template operator()<int8_t>();
        break;
    default:
        throw std::runtime_error("unsupported SDF datatype");
    }
}

/* numpy-semantics accumulator over an element stream: sums in stream order,
 * argmax = FIRST occurrence. All ranks feed identical streams, so results
 * are rank-identical and no MPI reduction is needed. */
struct ArrAcc
{
    int64_t n = 0, nan = 0, argmax = 0;
    double sum = 0.0, sumsq = 0.0, absmax = -1.0;
    bool any = false;
    double vmin = 0.0, vmax = 0.0;

    template <typename T>
    void
    feed(T const * v, int64_t count)
    {
        for (int64_t i = 0; i < count; ++i)
        {
            double const x = double(v[i]);
            ++n;
            if (!any)
            {
                vmin = vmax = x;
                any = true;
            }
            else
            {
                if (x < vmin)
                    vmin = x;
                if (x > vmax)
                    vmax = x;
            }
            if (std::isnan(x))
            {
                ++nan;
                continue;
            }
            sum += x;
            sumsq += x * x;
            double const ax = std::fabs(x);
            if (ax > absmax)
            {
                absmax = ax;
                argmax = n - 1;
            }
        }
    }
};

/* Stream one block in collective slab chunks. */
ArrAcc
stream(SdfFile & f, sdf_block_t const & b, int64_t chunk)
{
    ArrAcc acc;
    int64_t const total = b.nelements;
    for (int64_t start = 0; start < total; start += chunk)
    {
        int64_t const count = std::min(chunk, total - start);
        withType(b.datatype,
                 [&]<typename T>()
                 {
                     auto buf = readPointSlab<T>(f, b, start, count);
                     acc.feed(buf.get(), count);
                 });
    }
    return acc;
}

std::string
dimsJson(sdf_block_t const & b)
{
    std::string s = "[";
    for (int d = 0; d < b.ndims; ++d)
        s += (d ? ", " : "") + std::to_string(b.dims[d]);
    return s + "]";
}

void
arrStatsJson(std::ostringstream & j, ArrAcc const & a, sdf_block_t const & b)
{
    // F-order unravel of the flat argmax: element lin has index
    // (lin / prod(dims<d)) % dims[d] on axis d
    std::string idx = "[";
    int64_t lin = a.argmax, strides = 1;
    for (int d = 0; d < b.ndims; ++d)
    {
        if (d)
            idx += ", ";
        idx += std::to_string((lin / strides) % b.dims[d]);
        strides *= b.dims[d];
    }
    idx += "]";
    j << "{\"shape\": " << dimsJson(b) << ", \"sum\": " << num(a.sum)
      << ", \"absmax\": " << num(a.absmax < 0 ? 0.0 : a.absmax)
      << ", \"absmax_index\": " << idx << ", \"sumsq\": " << num(a.sumsq)
      << ", \"nan_count\": " << a.nan << "}";
}

void
gridJson(std::ostringstream & j, SdfFile & f, sdf_block_t const * m)
{
    if (!m)
    {
        j << "null";
        return;
    }
    // EPOCH embeds the axis node values in the mesh block itself,
    // concatenated per dimension (cf. convert.cpp meshGeometry)
    std::vector<double> nodes;
    withType(m->datatype,
             [&]<typename T>()
             {
                 auto raw = readWhole<T>(f, *m);
                 nodes.reserve(raw.size());
                 for (auto x : raw)
                     nodes.push_back(double(x));
             });
    std::vector<std::vector<double>> axes;
    size_t pos = 0;
    for (int d = 0; d < m->ndims; ++d)
    {
        size_t const len = size_t(m->dims[d]);
        if (pos + len > nodes.size())
            throw std::runtime_error("mesh data shorter than dims");
        axes.emplace_back(nodes.begin() + pos, nodes.begin() + pos + len);
        pos += len;
    }
    auto listd = [](std::vector<double> const & v)
    {
        std::string s = "[";
        for (size_t i = 0; i < v.size(); ++i)
            s += (i ? ", " : "") + num(v[i]);
        return s + "]";
    };
    std::vector<double> origin, spacing, end, nonu;
    std::string shape = "[";
    for (size_t d = 0; d < axes.size(); ++d)
    {
        auto const & a = axes[d];
        size_t const n = a.size();
        origin.push_back(n ? a.front() : 0.0);
        spacing.push_back(n > 1 ? a[1] - a[0] : 0.0);
        end.push_back(n ? a.back() : 0.0);
        double nu = 0.0;
        if (n > 2)
        {
            double const mean = (a.back() - a.front()) / double(n - 1);
            for (size_t i = 0; i + 1 < n; ++i)
                nu = std::max(nu, std::fabs((a[i + 1] - a[i]) - mean));
        }
        nonu.push_back(nu);
        shape += (d ? ", " : "") + std::to_string(n);
    }
    shape += "]";
    j << "{\"origin\": " << listd(origin) << ", \"spacing\": "
      << listd(spacing) << ", \"end\": " << listd(end)
      << ", \"shape\": " << shape << ", \"nonuniformity\": " << listd(nonu)
      << "}";
}

sdf_block_t *
findVar(SpeciesData const & sp, std::string const & var)
{
    std::string const suf = "_" + sp.species;
    for (sdf_block_t * b : sp.vars)
    {
        std::string const id = b->id ? b->id : "";
        // modern EPOCH ids: '<var>/<species...>' (species part may be
        // truncated at 32 chars, so match only the var prefix)
        if (id.size() > var.size() + 1 && id[var.size()] == '/' &&
            id.compare(0, var.size(), var) == 0)
            return b;
        // pre-1.3 ids: '<var>_<species>'
        if (id.size() > suf.size() &&
            id.compare(id.size() - suf.size(), suf.size(), suf) == 0 &&
            id.compare(0, id.size() - suf.size(), var) == 0)
            return b;
    }
    return nullptr;
}

std::string
sanitizeKey(std::string const & s)
{
    std::string out = s;
    for (char & c : out)
        if (!std::isalnum(static_cast<unsigned char>(c)))
            c = '_';
    return out;
}

void
speciesJson(std::ostringstream & j, SdfFile & f, SpeciesData const & sp,
            int64_t chunk)
{
    auto grab = [&](std::string const & var) { return findVar(sp, var); };
    sdf_block_t *bx = grab("x"), *by = grab("y"), *bz = grab("z"),
                *bw = grab("weight");
    if (!bw)
        bw = grab("w"); // 'weight/electron' in modern files, 'w_..' legacy
    // EPOCH >= 1.3 stores the positions as three contiguous axis arrays
    // inside the point mesh block; expose each axis as a synthetic
    // metadata-only block so readPointSlab streams it like a variable.
    std::unique_ptr<sdf_block_t[]> meshAxes;
    if ((!bx || !by || !bz) && sp.mesh &&
        (sp.mesh->datatype == SDF_DATATYPE_REAL8 ||
         sp.mesh->datatype == SDF_DATATYPE_REAL4))
    {
        int64_t const ts = sp.mesh->datatype == SDF_DATATYPE_REAL4 ? 4 : 8;
        int64_t elemOff = 0;
        meshAxes.reset(new sdf_block_t[3]);
        sdf_block_t ** dst[3] = {&bx, &by, &bz};
        for (int d = 0; d < sp.mesh->ndims && d < 3; ++d)
        {
            sdf_block_t & v = meshAxes[d];
            v = *sp.mesh; // shallow copy: only data_location/nelements used
            v.data_location += elemOff * ts;
            v.nelements = sp.mesh->dims[d];
            elemOff += sp.mesh->dims[d];
            *dst[d] = &v;
        }
    }
    if (!bx || !by || !bz || !bw)
    {
        j << "{}"; // analyze_sdf skips species without positions, too
        return;
    }
    sdf_block_t *bpx = grab("px"), *bpy = grab("py"), *bpz = grab("pz"),
                *bid = grab("id");
    bool const mom = bpx && bpy && bpz;

    int64_t n = bx->nelements;
    auto cap = [&](sdf_block_t * b)
    { if (b) n = std::min(n, b->nelements); };
    cap(by); cap(bz); cap(bw);
    if (mom) { cap(bpx); cap(bpy); cap(bpz); }
    cap(bid);

    int64_t cnt = 0, idsum = 0;
    int64_t idmin = INT64_MAX, idmax = INT64_MIN;
    double sumw = 0.0, cen[3] = {0.0, 0.0, 0.0}, sumg = 0.0, maxg = 0.0;
    double ext[3][2] = {{0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}};
    bool first = true;

    auto slab = [&](sdf_block_t * b, int64_t start, int64_t c)
    {
        std::unique_ptr<double[]> out;
        withType(b->datatype,
                 [&]<typename T>()
                 {
                     auto buf = readPointSlab<T>(f, *b, start, c);
                     out.reset(new double[c]);
                     for (int64_t i = 0; i < c; ++i)
                         out[i] = double(buf[i]);
                 });
        return out;
    };

    for (int64_t start = 0; start < n; start += chunk)
    {
        int64_t const c = std::min(chunk, n - start);
        auto xb = slab(bx, start, c), yb = slab(by, start, c),
             zb = slab(bz, start, c), wb = slab(bw, start, c);
        std::unique_ptr<double[]> pxb, pyb, pzb;
        if (mom)
        {
            pxb = slab(bpx, start, c);
            pyb = slab(bpy, start, c);
            pzb = slab(bpz, start, c);
        }
        if (first)
        {
            ext[0][0] = ext[0][1] = xb[0];
            ext[1][0] = ext[1][1] = yb[0];
            ext[2][0] = ext[2][1] = zb[0];
            if (c)
                first = false;
        }
        for (int64_t i = 0; i < c; ++i)
        {
            ++cnt;
            sumw += wb[i];
            cen[0] += xb[i] * wb[i];
            cen[1] += yb[i] * wb[i];
            cen[2] += zb[i] * wb[i];
            double g = 1.0;
            if (mom)
                g = std::sqrt(1.0 + pxb[i] * pxb[i] + pyb[i] * pyb[i] +
                              pzb[i] * pzb[i]);
            sumg += g;
            if (g > maxg)
                maxg = g;
            for (int k = 0; k < 3; ++k)
            {
                double const v = k == 0 ? xb[i] : k == 1 ? yb[i] : zb[i];
                if (v < ext[k][0])
                    ext[k][0] = v;
                if (v > ext[k][1])
                    ext[k][1] = v;
            }
        }
        if (bid)
        {
            withType(bid->datatype,
                     [&]<typename T>()
                     {
                         auto buf = readPointSlab<T>(f, *bid, start, c);
                         for (int64_t i = 0; i < c; ++i)
                         {
                             int64_t const v = int64_t(buf[i]);
                             idsum += v;
                             idmin = std::min(idmin, v);
                             idmax = std::max(idmax, v);
                         }
                     });
        }
    }

    double const inv = cnt ? 1.0 / double(cnt) : 0.0;
    j << "{\"n\": " << cnt << ", \"sum_w\": " << num(sumw)
      << ", \"mean_w\": " << num(sumw * inv) << ", \"centroid\": ["
      << num(cen[0]) << ", " << num(cen[1]) << ", " << num(cen[2]) << "], "
      << "\"mean_gamma\": " << num(sumg * inv)
      << ", \"max_gamma\": " << num(maxg) << ", \"sum_gamma\": " << num(sumg)
      << ", \"extent\": [[" << num(cnt ? ext[0][0] : 0.0) << ", "
      << num(cnt ? ext[0][1] : 0.0) << "], ["
      << num(cnt ? ext[1][0] : 0.0) << ", " << num(cnt ? ext[1][1] : 0.0)
      << "], [" << num(cnt ? ext[2][0] : 0.0) << ", "
      << num(cnt ? ext[2][1] : 0.0) << "]]";
    if (bid && cnt)
        j << ", \"id_sum\": " << idsum << ", \"id_min\": " << idmin
          << ", \"id_max\": " << idmax;
    j << "}";
}

} // namespace

int
main(int argc, char ** argv)
{
    MPI_Init(&argc, &argv);
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    Args a;
    try
    {
        for (int i = 1; i < argc; ++i)
        {
            std::string const k = argv[i];
            auto next = [&]() -> std::string
            {
                if (i + 1 >= argc)
                    throw std::runtime_error("missing value for " + k);
                return argv[++i];
            };
            if (k == "-p")
                a.dir = next();
            else if (k == "-g")
                a.pattern = next();
            else if (k == "-o")
                a.out = next();
            else if (k == "--fields")
            {
                a.fields.clear();
                std::stringstream ss(next());
                std::string s;
                while (std::getline(ss, s, ','))
                    if (!s.empty())
                        a.fields.push_back(s);
            }
            else if (k == "--chunk")
                a.chunk = std::atoll(next().c_str());
            else
                throw std::runtime_error("unknown argument " + k);
        }
        if (a.dir.empty())
            throw std::runtime_error("-p DIR required");

        auto const files = listFiles(a);
        if (files.empty())
            throw std::runtime_error("no files: " + a.dir + "/" +
                                     a.pattern);

        std::ostringstream j;
        j << "{\"backend\": \"sdfstats-mpi\", \"source\": \"" << a.dir
          << "\", \"shard\": \"0/1\", \"iterations\": {";
        bool firstIt = true;
        for (auto const & path : files)
        {
            SdfFile f = SdfFile::open(MPI_COMM_WORLD, path);
            auto map = classify(f.blocks());
            j << (firstIt ? "\n" : ",\n") << "\"" << f.step() << "\": {";
            firstIt = false;
            j << "\"time\": " << num(f.time())
              << ", \"dt\": " << (map.hasDt ? num(map.dt) : "null")
              << ", \"grid\": ";
            sdf_block_t * g = nullptr;
            int gScore = -1;
            for (sdf_block_t * m : map.meshes)
            {
                std::string const mid = m->id ? m->id : "";
                int score = (mid == "grid")             ? 2
                            : (mid == "general_grid")   ? 1
                            : (mid.size() >= 4 &&
                               mid.compare(mid.size() - 4, 4, "_mid") == 0)
                                ? -1
                                : 0;
                if (score > gScore)
                {
                    gScore = score;
                    g = m;
                }
            }
            gridJson(j, f, g);
            j << ", \"fields\": {";
            bool first = true;
            for (auto const & fld : a.fields)
                for (sdf_block_t * b : map.fields)
                    if (std::strcmp(b->id ? b->id : "", fld.c_str()) == 0)
                    {
                        j << (first ? "" : ", ") << "\"" << fld << "\": ";
                        first = false;
                        arrStatsJson(j, stream(f, *b, a.chunk), *b);
                        break;
                    }
            j << "}, \"species\": {";
            first = true;
            std::vector<std::string> names;
            for (auto const & kv : map.species)
                names.push_back(kv.first);
            std::sort(names.begin(), names.end());
            for (auto const & name : names)
            {
                j << (first ? "" : ", ") << "\"" << sanitizeKey(name)
                  << "\": ";
                first = false;
                speciesJson(j, f, map.species.at(name), a.chunk);
            }
            j << "}}";
            if (rank == 0)
                std::fprintf(stderr, "sdfstats: %s\n", path.c_str());
        }
        j << "}}\n";

        if (rank == 0)
        {
            std::FILE * o = std::fopen(a.out.c_str(), "w");
            if (!o)
                throw std::runtime_error("cannot write " + a.out);
            std::string const s = j.str();
            std::fwrite(s.data(), 1, s.size(), o);
            std::fclose(o);
            std::fprintf(stderr, "sdfstats: wrote %s\n", a.out.c_str());
        }
    }
    catch (std::exception const & e)
    {
        std::fprintf(stderr, "sdfstats[r%d]: %s\n", rank, e.what());
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    MPI_Finalize();
    return 0;
}
