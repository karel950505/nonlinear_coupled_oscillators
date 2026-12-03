#include "nco/config.hpp"
#include "nco/legacy.hpp"
#include "nco/solver.hpp"

#include <iostream>
#include <string>

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: closed_kuramoto <input> <outdir> <sin|cos|phase>\n";
        return 1;
    }

    nco::SimConfig cfg;
    std::string error;
    if (!nco::read_legacy_param_file(argv[1], cfg, &error)) {
        std::cerr << "Error: " << error << "\n";
        return 1;
    }
    if (!nco::parse_activity(argv[3], cfg.activity)) {
        std::cerr << "Error: invalid activity: " << argv[3] << "\n";
        return 1;
    }

    cfg.model = nco::Model::Kuramoto;
    cfg.topology = nco::Topology::Ring;
    cfg.naming = nco::OutputNaming::LegacyParam;
    cfg.binarize = true;
    cfg.transposed = nco::TriState::False;
    cfg.path = argv[2];
    cfg.legacyInputName = argv[1];
    cfg.legacyActivity = argv[3];

    return nco::run(cfg);
}
