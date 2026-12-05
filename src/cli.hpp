#pragma once
//
// Command line configuration.
//
#include <string>
#include <vector>

namespace sdf2opmd
{
struct Cli
{
    std::string dir;            // directory containing .sdf files
    std::string files;          // colon-separated list of .sdf files (subset)
    std::string pattern;        // glob to filter directory scan (e.g.
                                // normal_*.sdf)
    std::string outdir;         // output directory (default: dir)
    std::string name = "simData_%04T.bp"; // iteration file pattern
    std::vector<std::string> fields;  // field filter (empty = all)
    std::vector<std::string> species; // species filter (empty = all)
    std::string author = "sdf2opmd";
    std::string machine = "";
    std::string engine;         // raw adios2 JSON config fragment (optional)
    std::string compress;       // blosc sub-compressor for BP5 output,
                                // "cname" or "cname:level" (blosclz, lz4,
                                // lz4hc, zlib, zstd; level 0-9) - empty = off
    bool info = false;          // print SDF block table, don't convert
    bool quiet = false;
    int shards = 1;             // split ranks into K isolated sub-worlds,
                                // each converting its own byte-balanced
                                // slice of the inputs (embarrassingly
                                // parallel, no cross-group communication)

    // Parses argv. Returns std::nullopt when the program should exit without
    // doing work (--help was shown or a parse error occurred).
    static Cli
    parse(int argc, char * * argv);

    // Resolves --dir/--files to a sorted, de-duplicated list of input files.
    std::vector<std::string>
    resolveFiles() const;
};

std::vector<std::string>
splitList(std::string const & csv, char sep = ':');

} // namespace sdf2opmd
