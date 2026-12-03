#include "nco/config.hpp"
#include "nco/legacy.hpp"
#include "nco/solver.hpp"

#include <iostream>
#include <string>

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: kuramoto_random_graph <input> <outdir>\n";
        return 1;
    }

    nco::SimConfig cfg;
    std::string error;
    if (!nco::read_legacy_graph_file(argv[1], cfg, &error)) {
        std::cerr << "Error: " << error << "\n";
        return 1;
    }

    cfg.path = argv[2];
    cfg.legacyInputName = argv[1];

    return nco::run(cfg);
}
