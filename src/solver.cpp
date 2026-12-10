#include "nco/solver.hpp"

#include "nco/analysis.hpp"
#include "nco/filenames.hpp"
#include "nco/initial_conditions.hpp"
#include "nco/models.hpp"
#include "nco/topology.hpp"

#include <gsl/gsl_errno.h>
#include <gsl/gsl_odeiv2.h>

#include <climits>
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

namespace nco {
namespace {

struct OdeParams {
    const SimConfig* cfg = nullptr;
    const std::vector<std::vector<Neighbor>>* neighbors = nullptr;
    const std::vector<char>* isControl = nullptr;
    int stateDim = 1;
};

bool is_control(const OdeParams& params, int index) {
    if (index < 0 || index >= params.cfg->N) {
        return false;
    }
    return (*params.isControl)[static_cast<std::size_t>(index)] != 0;
}

bool neighbor_allowed(const OdeParams& params, int k, const Neighbor& neighbor) {
    switch (params.cfg->controlMode) {
        case ControlMode::None:
            return true;
        case ControlMode::Influential:
            // Only non-control nodes receive coupling.
            return !is_control(params, k);
        case ControlMode::AbsorbantControls:
            return is_control(params, neighbor.controlIndex);
        case ControlMode::AbsorbantOthers:
            return !is_control(params, neighbor.controlIndex);
    }
    return true;
}

int rhs(double /*x*/, const double y[], double f[], void* raw) {
    const OdeParams& params = *static_cast<OdeParams*>(raw);
    const SimConfig& cfg = *params.cfg;
    const int N = cfg.N;

    // Preserve the original scalar arithmetic for the two legacy models so
    // their golden outputs remain bit-identical.
    if (cfg.model == Model::Kuramoto || cfg.model == Model::ALZ) {
        for (int k = 0; k < N; ++k) {
            double sum = 0.0;
            for (const Neighbor& neighbor :
                 (*params.neighbors)[static_cast<std::size_t>(k)]) {
                if (!neighbor_allowed(params, k, neighbor)) {
                    continue;
                }
                if (cfg.model == Model::Kuramoto) {
                    sum += neighbor.weight * std::sin(y[neighbor.index] - y[k]);
                } else {
                    sum += neighbor.weight * std::cos(y[neighbor.index]);
                }
            }
            f[k] = cfg.Wk[static_cast<std::size_t>(k)] +
                   cfg.Gammak[static_cast<std::size_t>(k)] * std::cos(y[k]) +
                   cfg.Kk[static_cast<std::size_t>(k)] * sum;
        }
        return GSL_SUCCESS;
    }

    model_rhs(cfg, *params.neighbors, *params.isControl, y, f);
    return GSL_SUCCESS;
}

double transform_activity(const double* nodeState, const SimConfig& cfg) {
    if (cfg.model != Model::Kuramoto && cfg.model != Model::ALZ) {
        return model_observable(nodeState, cfg);
    }

    const double phase = nodeState[0];
    switch (cfg.activity) {
        case Activity::Sin:
            return std::sin(phase);
        case Activity::Cos:
            return std::cos(phase);
        case Activity::Phase:
        default:
            // The legacy positional solvers (solverCKInput / solverALZInput)
            // binarize the folded angle asin(sin(y)) instead of the raw phase.
            if (cfg.naming == OutputNaming::LegacyParam) {
                return std::asin(std::sin(phase));
            }
            return phase;
    }
}

std::string activity_path(const SimConfig& cfg, bool pert) {
    if (cfg.model != Model::Kuramoto && cfg.model != Model::ALZ) {
        return model_filename(cfg, pert, false,
                              cfg.naming == OutputNaming::ModernControl);
    }
    switch (cfg.naming) {
        case OutputNaming::LegacyParam:
            return cfg.path + "binarized_activity_" + cfg.legacyActivity + "_" +
                   cfg.legacyInputName;
        case OutputNaming::LegacyGraph:
            return cfg.path + (pert ? "pert_" : "") + "binarized_activity_" +
                   cfg.legacyInputName;
        case OutputNaming::ModernGraph:
            return graph_filename(cfg, pert, false);
        case OutputNaming::ModernControl:
            return modern_filename(cfg, pert, false, true);
        case OutputNaming::ModernNoControl:
        default:
            return modern_filename(cfg, pert, false, false);
    }
}

std::string transposed_path(const SimConfig& cfg, bool pert) {
    if (cfg.model != Model::Kuramoto && cfg.model != Model::ALZ) {
        return model_filename(cfg, pert, true,
                              cfg.naming == OutputNaming::ModernControl);
    }
    switch (cfg.naming) {
        case OutputNaming::LegacyParam:
            return cfg.path + "transposed_binarized_activity_" + cfg.legacyInputName;
        case OutputNaming::LegacyGraph:
            return cfg.path + (pert ? "pert_" : "") +
                   "transposed_binarized_activity_" + cfg.legacyInputName;
        case OutputNaming::ModernGraph:
            return graph_filename(cfg, pert, true);
        case OutputNaming::ModernControl:
            return modern_filename(cfg, pert, true, true);
        case OutputNaming::ModernNoControl:
        default:
            return modern_filename(cfg, pert, true, false);
    }
}

std::string phase_path(const SimConfig& cfg, bool pert) {
    return cfg.path + (pert ? "pert_" : "") + "phase_" + cfg.legacyInputName;
}

void write_activity_row(std::ofstream& output,
                        const std::vector<double>& activity,
                        const std::vector<char>& isControl,
                        bool binarize,
                        bool exclusive) {
    for (std::size_t k = 0; k < activity.size(); ++k) {
        if (exclusive && isControl[k] != 0) {
            continue;
        }
        if (binarize) {
            output << activity[k];
        } else {
            output << activity[k] << " ";
        }
    }
    output << '\n';
}

bool solve_once(const SimConfig& cfg,
                int timeSteps,
                const std::vector<std::vector<Neighbor>>& neighbors,
                const std::vector<char>& isControl,
                const std::vector<double>& starting,
                bool pert) {
    const int N = cfg.N;
    const int stateDim = state_dimension(cfg.model);
    const bool legacyGraph = cfg.naming == OutputNaming::LegacyGraph;

    const bool writeActivity =
        (cfg.transposed != TriState::Only) || legacyGraph;
    const bool writeTransposed =
        (cfg.transposed == TriState::True) ||
        (cfg.transposed == TriState::Only) || legacyGraph;
    const bool writePhase = legacyGraph;

    std::ofstream activityFile;
    std::ofstream transposedFile;
    std::ofstream phaseFile;

    if (writeActivity) {
        const std::string path = activity_path(cfg, pert);
        activityFile.open(path);
        if (!activityFile) {
            std::cerr << "Error: cannot open output file: " << path << "\n";
            return false;
        }
    }
    if (writeTransposed) {
        const std::string path = transposed_path(cfg, pert);
        transposedFile.open(path);
        if (!transposedFile) {
            std::cerr << "Error: cannot open output file: " << path << "\n";
            return false;
        }
    }
    if (writePhase) {
        const std::string path = phase_path(cfg, pert);
        phaseFile.open(path);
        if (!phaseFile) {
            std::cerr << "Error: cannot open output file: " << path << "\n";
            return false;
        }
    }

    std::vector<double> transposedData;
    if (writeTransposed) {
        transposedData.assign((static_cast<std::size_t>(timeSteps) + 1) *
                                  static_cast<std::size_t>(N),
                              0.0);
    }

    OdeParams params{&cfg, &neighbors, &isControl, stateDim};
    const std::size_t systemSize =
        static_cast<std::size_t>(N) * static_cast<std::size_t>(stateDim);
    gsl_odeiv2_system system = {rhs, nullptr, systemSize, &params};

    struct DriverDeleter {
        void operator()(gsl_odeiv2_driver* d) const {
            if (d != nullptr) {
                gsl_odeiv2_driver_free(d);
            }
        }
    };
    std::unique_ptr<gsl_odeiv2_driver, DriverDeleter> driver(
        gsl_odeiv2_driver_alloc_y_new(
            &system, gsl_odeiv2_step_rkf45, cfg.hstart, cfg.absTol, cfg.relTol));
    if (!driver) {
        std::cerr << "Error: cannot allocate GSL integrator\n";
        return false;
    }

    std::vector<double> y = starting;
    std::vector<double> activity(static_cast<std::size_t>(N), 0.0);
    double x = 0.0;
    const double x0 = 0.0;
    const double xf = static_cast<double>(cfg.T);

    for (int i = 0; i <= timeSteps; ++i) {
        const double xi = x0 + static_cast<double>(i) * (xf - x0) /
                                   static_cast<double>(timeSteps);
        const int status = gsl_odeiv2_driver_apply(driver.get(), &x, xi, y.data());
        if (status != GSL_SUCCESS) {
            std::cerr << "Error: GSL integration failed with status " << status
                      << "\n";
            return false;
        }

        for (int k = 0; k < N; ++k) {
            const double* nodeState =
                &y[static_cast<std::size_t>(k) *
                   static_cast<std::size_t>(stateDim)];
            activity[static_cast<std::size_t>(k)] =
                transform_activity(nodeState, cfg);
        }

        if (writePhase && phaseFile) {
            for (int k = 0; k < N; ++k) {
                phaseFile << y[static_cast<std::size_t>(k) *
                               static_cast<std::size_t>(stateDim)]
                          << " ";
            }
            phaseFile << '\n';
        }

        if (cfg.binarize) {
            double sum = 0.0;
            int count = 0;
            for (int k = 0; k < N; ++k) {
                if (cfg.exclusive && isControl[static_cast<std::size_t>(k)] != 0) {
                    continue;
                }
                sum += activity[static_cast<std::size_t>(k)];
                ++count;
            }
            const double mean = count > 0 ? sum / static_cast<double>(count) : 0.0;
            for (int k = 0; k < N; ++k) {
                activity[static_cast<std::size_t>(k)] =
                    comparative(activity[static_cast<std::size_t>(k)], mean) >= 0
                        ? 1.0
                        : 0.0;
            }
        }

        if (writeActivity && activityFile) {
            write_activity_row(activityFile, activity, isControl, cfg.binarize,
                               cfg.exclusive);
        }

        if (writeTransposed) {
            for (int k = 0; k < N; ++k) {
                transposedData[static_cast<std::size_t>(i) *
                                   static_cast<std::size_t>(N) +
                               static_cast<std::size_t>(k)] =
                    activity[static_cast<std::size_t>(k)];
            }
        }
    }

    if (writeTransposed && transposedFile) {
        const int start = cfg.transient + (cfg.transient != 0 ? 1 : 0);
        for (int k = 0; k < N; ++k) {
            if (cfg.exclusive && isControl[static_cast<std::size_t>(k)] != 0) {
                continue;
            }
            for (int i = start; i <= timeSteps; ++i) {
                const double value =
                    transposedData[static_cast<std::size_t>(i) *
                                       static_cast<std::size_t>(N) +
                                   static_cast<std::size_t>(k)];
                if (cfg.binarize) {
                    transposedFile << value;
                } else {
                    transposedFile << value << " ";
                }
            }
            transposedFile << '\n';
        }
    }
    return true;
}

}  // namespace

int run(SimConfig cfg) {
    if (cfg.N <= 0 || cfg.T <= 0 || cfg.deltaT <= 0.0 ||
        (cfg.range == 0 && cfg.graphGenerator == GraphGenerator::None)) {
        std::cerr << "Error: N, T, deltaT must be positive and range nonzero\n";
        return 1;
    }
    std::string modelError;
    if (!validate_model_config(cfg, &modelError)) {
        std::cerr << "Error: " << modelError << "\n";
        return 1;
    }
    const double rawSteps = static_cast<double>(cfg.T) / cfg.deltaT;
    if (rawSteps <= 0.0 || rawSteps > static_cast<double>(INT_MAX - 1)) {
        std::cerr << "Error: T/deltaT must be positive and within valid integer range\n";
        return 1;
    }
    const int timeSteps = static_cast<int>(rawSteps);

    const std::size_t n = static_cast<std::size_t>(cfg.N);
    const int stateDim = state_dimension(cfg.model);
    if (cfg.Wk.empty()) {
        cfg.Wk.assign(n, cfg.W);
    }
    if (cfg.Gammak.empty()) {
        cfg.Gammak.assign(n, cfg.Gamma);
    }
    if (cfg.Kk.empty()) {
        cfg.Kk.resize(n);
        if (uses_alternating_k(cfg.model)) {
            // The legacy generators alternate the sign of K with the node index.
            for (std::size_t i = 0; i < n; ++i) {
                cfg.Kk[i] = (i % 2 == 0) ? cfg.K : -cfg.K;
            }
        } else {
            cfg.Kk.assign(n, cfg.K);
        }
    }
    if (cfg.Wk.size() != n || cfg.Gammak.size() != n || cfg.Kk.size() != n) {
        std::cerr << "Error: per-node parameter arrays must have length N\n";
        return 1;
    }

    std::vector<std::vector<Neighbor>> neighbors;
    // ----- handle random-graph generator -------------------------------------------------
    if (cfg.graphGenerator != GraphGenerator::None) {
        if (cfg.range == 0) cfg.range = 1;               // keep naming consistent
        if (cfg.topology != Topology::Graph) {
            std::cerr << "Error: random graph generation requires graph topology\n";
            return 1;
        }
        std::string err;
        if (!validate_random_graph(cfg, &err)) {
            std::cerr << "Error: " << err << "\n";
            return 1;
        }
        neighbors = build_random_graph(cfg);
    } else {
        try {
            if (cfg.topology == Topology::Ring) {
                neighbors = build_ring_neighbors(cfg.N, cfg.range);
            } else {
                if (cfg.adjacency.empty()) {
                    if (cfg.adjFile.empty()) {
                        std::cerr << "Error: graph topology requires --adjacency\n";
                        return 1;
                    }
                    cfg.adjacency = read_adjacency(cfg.adjFile, cfg.N);
                }
                if (cfg.adjacency.size() != n) {
                    std::cerr << "Error: adjacency must have N rows\n";
                    return 1;
                }
                neighbors = cfg.adjacency;
            }
        } catch (const std::exception& error) {
            std::cerr << "Error: " << error.what() << "\n";
            return 1;
        }
    }

    if (cfg.controlUnitsCount < 0 || cfg.controlUnitsCount > cfg.N) {
        std::cerr << "Error: control-unit count must be between 0 and N\n";
        return 1;
    }

    std::vector<char> isControl(n, 0);
    if (cfg.controlUnitsCount > 0) {
        if (cfg.controlUnits.empty()) {
            // The legacy helpers each called srand() independently.
            seed_rng(cfg.seed);
            if (!cfg.cuFile.empty()) {
                if (!read_control_units(cfg.cuFile, cfg.N, cfg.controlUnitsCount,
                                        cfg.controlUnits)) {
                    return 1;
                }
            } else {
                random_control_units(cfg.N, cfg.controlUnitsCount, cfg.controlUnits);
            }
        }
        if (static_cast<int>(cfg.controlUnits.size()) < cfg.controlUnitsCount) {
            std::cerr << "Error: not enough control-unit indices\n";
            return 1;
        }
        for (int i = 0; i < cfg.controlUnitsCount; ++i) {
            const int index = cfg.controlUnits[static_cast<std::size_t>(i)];
            if (index < 0 || index >= cfg.N) {
                std::cerr << "Error: control-unit index out of range: " << index
                          << "\n";
                return 1;
            }
            isControl[static_cast<std::size_t>(index)] = 1;
        }
        if (cfg.writeControlUnits) {
            write_control_units(cfg.controlUnits);
        }
    }

    if (cfg.initialState.empty()) {
        if (!cfg.icFile.empty()) {
            if (!read_initial_conditions(cfg.icFile, cfg.N, cfg.initialState,
                                         stateDim)) {
                return 1;
            }
        } else {
            seed_rng(cfg.seed);
            if (cfg.model == Model::Kuramoto || cfg.model == Model::ALZ) {
                random_phases(cfg.N, cfg.initialState);
            } else {
                random_model_state(cfg, cfg.initialState);
            }
            if (cfg.writeInitialConditions) {
                write_starting(cfg.initialState);
            }
        }
    }
    const std::size_t expectedStateSize =
        n * static_cast<std::size_t>(stateDim);
    if (cfg.initialState.size() != expectedStateSize) {
        std::cerr << "Error: initial-state array must have length N * "
                  << stateDim << "\n";
        return 1;
    }

    if (!solve_once(cfg, timeSteps, neighbors, isControl, cfg.initialState, false)) {
        return 1;
    }

    if (cfg.perturbation) {
        std::vector<double> perturbed = cfg.initialState;
        if (cfg.model == Model::Kuramoto || cfg.model == Model::ALZ) {
            bit_flip(cfg.N / 2, cfg.activity, perturbed);
        } else {
            perturb_model_state(cfg, perturbed);
        }
        if (!solve_once(cfg, timeSteps, neighbors, isControl, perturbed, true)) {
            return 1;
        }
    }

    return 0;
}

}  // namespace nco
