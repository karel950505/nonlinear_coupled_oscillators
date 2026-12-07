#pragma once

#include "nco/config.hpp"
#include "nco/solver.hpp"

#include <unistd.h>

#include <cerrno>
#include <climits>
#include <cstdlib>
#include <iostream>
#include <string>

namespace nco {
namespace wrappers {

inline bool parse_int_arg(const char* str, int& value) {
    if (str == nullptr || *str == '\0') {
        return false;
    }
    char* end = nullptr;
    errno = 0;
    const long val = std::strtol(str, &end, 10);
    if (errno != 0 || end == str || *end != '\0' || val < INT_MIN || val > INT_MAX) {
        return false;
    }
    value = static_cast<int>(val);
    return true;
}

inline bool parse_double_arg(const char* str, double& value) {
    if (str == nullptr || *str == '\0') {
        return false;
    }
    char* end = nullptr;
    errno = 0;
    const double val = std::strtod(str, &end);
    if (errno != 0 || end == str || *end != '\0') {
        return false;
    }
    value = val;
    return true;
}

inline int run_legacy_cli(int argc, char** argv, bool alz, bool graph,
                          bool control, bool cumulative,
                          const char* defaultActivity, const char* usage) {
    int N = 0, T = 0, range = 0, transient = 0, controlCount = 0;
    double deltaT = 0.0, W = 0.0, Gamma = 0.0, K = 0.0;
    std::string path = "./";
    std::string activity = defaultActivity;
    std::string perturbation = "False";
    std::string transposed = "False";
    std::string binarize = "False";
    std::string adjFile;
    std::string controlModel = "Influential";
    std::string exclusive = "False";
    std::string icSource = "random", icFile;
    std::string cuSource = "random", cuFile;
    std::string seedText = "0";

    int current = 0;
    while ((current = getopt(argc, argv,
                             "N:T:d:r:w:g:k:p:a:s:t:x:b:A:c:m:e:i:f:u:v:S:h")) !=
           -1) {
        switch (current) {
            case 'N':
                if (!parse_int_arg(optarg, N)) {
                    std::cerr << "Error: invalid integer for -N: " << optarg << "\n";
                    return 1;
                }
                break;
            case 'T':
                if (!parse_int_arg(optarg, T)) {
                    std::cerr << "Error: invalid integer for -T: " << optarg << "\n";
                    return 1;
                }
                break;
            case 'd':
                if (!parse_double_arg(optarg, deltaT)) {
                    std::cerr << "Error: invalid double for -d: " << optarg << "\n";
                    return 1;
                }
                break;
            case 'r':
                if (!parse_int_arg(optarg, range)) {
                    std::cerr << "Error: invalid integer for -r: " << optarg << "\n";
                    return 1;
                }
                break;
            case 'w':
                if (!parse_double_arg(optarg, W)) {
                    std::cerr << "Error: invalid double for -w: " << optarg << "\n";
                    return 1;
                }
                break;
            case 'g':
                if (!parse_double_arg(optarg, Gamma)) {
                    std::cerr << "Error: invalid double for -g: " << optarg << "\n";
                    return 1;
                }
                break;
            case 'k':
                if (!parse_double_arg(optarg, K)) {
                    std::cerr << "Error: invalid double for -k: " << optarg << "\n";
                    return 1;
                }
                break;
            case 'p':
                path = optarg;
                break;
            case 'a':
                activity = optarg;
                break;
            case 's':
                perturbation = optarg;
                break;
            case 't':
                transposed = optarg;
                break;
            case 'x':
                if (!parse_int_arg(optarg, transient)) {
                    std::cerr << "Error: invalid integer for -x: " << optarg << "\n";
                    return 1;
                }
                break;
            case 'b':
                binarize = optarg;
                break;
            case 'A':
                adjFile = optarg;
                break;
            case 'c':
                if (!parse_int_arg(optarg, controlCount)) {
                    std::cerr << "Error: invalid integer for -c: " << optarg << "\n";
                    return 1;
                }
                break;
            case 'm':
                controlModel = optarg;
                break;
            case 'e':
                exclusive = optarg;
                break;
            case 'i':
                icSource = optarg;
                break;
            case 'f':
                icFile = optarg;
                break;
            case 'u':
                cuSource = optarg;
                break;
            case 'v':
                cuFile = optarg;
                break;
            case 'S':
                seedText = optarg;
                break;
            case 'h':
                std::cout << usage;
                return 0;
            default:
                std::cerr << usage;
                return 1;
        }
    }

    if (N <= 0 || T <= 0 || deltaT <= 0.0 || range == 0 ||
        (graph && adjFile.empty())) {
        std::cerr << usage;
        return 1;
    }

    SimConfig cfg;
    cfg.N = N;
    cfg.T = T;
    cfg.deltaT = deltaT;
    cfg.range = range;
    cfg.W = W;
    cfg.Gamma = Gamma;
    cfg.K = K;
    cfg.model = alz ? Model::ALZ : Model::Kuramoto;
    cfg.topology = graph ? Topology::Graph : Topology::Ring;
    cfg.path = path;
    cfg.transient = transient;
    cfg.controlUnitsCount = controlCount;
    cfg.seed = std::strtoull(seedText.c_str(), nullptr, 10);
    cfg.adjFile = adjFile;

    if (!parse_activity(activity, cfg.activity)) {
        std::cerr << "Error: invalid activity: " << activity << "\n";
        return 1;
    }
    if (!parse_bool(perturbation, cfg.perturbation)) {
        std::cerr << "Error: invalid perturbation flag: " << perturbation << "\n";
        return 1;
    }
    if (!parse_tristate(transposed, cfg.transposed)) {
        std::cerr << "Error: invalid transposed flag: " << transposed << "\n";
        return 1;
    }
    if (!parse_bool(binarize, cfg.binarize)) {
        std::cerr << "Error: invalid binarize flag: " << binarize << "\n";
        return 1;
    }

    if (control) {
        if (controlModel == "Influential") {
            cfg.controlMode = ControlMode::Influential;
        } else if (controlModel == "Absorbant") {
            // The legacy CK solver counts control-unit neighbours; the ALZ
            // solver counts non-control neighbours.
            cfg.controlMode = alz ? ControlMode::AbsorbantOthers
                                  : ControlMode::AbsorbantControls;
        } else {
            std::cerr << "Error: Invalid model type\n";
            return 1;
        }
        if (!parse_bool(exclusive, cfg.exclusive)) {
            std::cerr << "Error: invalid exclusive flag: " << exclusive << "\n";
            return 1;
        }
    } else {
        cfg.controlMode = ControlMode::None;
    }

    if (cumulative) {
        cfg.writeInitialConditions = true;
        cfg.writeControlUnits = true;
        if (icSource == "file") {
            if (icFile.empty()) {
                std::cerr << "Error: Initial conditions file path not provided\n";
                return 1;
            }
            cfg.icFile = icFile;
        } else if (icSource != "random") {
            std::cerr << "Error: invalid initial-condition source: " << icSource
                      << "\n";
            return 1;
        }
        if (cuSource == "file") {
            if (cuFile.empty()) {
                std::cerr << "Error: Control units file path not provided\n";
                return 1;
            }
            cfg.cuFile = cuFile;
        } else if (cuSource != "random") {
            std::cerr << "Error: invalid control-unit source: " << cuSource
                      << "\n";
            return 1;
        }
    }

    if (graph) {
        cfg.naming = OutputNaming::ModernGraph;
    } else if (control) {
        cfg.naming = OutputNaming::ModernControl;
    } else {
        cfg.naming = OutputNaming::ModernNoControl;
    }

    return run(cfg);
}

}  // namespace wrappers
}  // namespace nco
