#include "nco/cli.hpp"

#include "nco/config.hpp"
#include "nco/legacy.hpp"
#include "nco/solver.hpp"

#include <getopt.h>

#include <cstdlib>
#include <iostream>
#include <string>

namespace nco {
namespace {

void print_usage(std::ostream& out) {
    out << "Usage: nco [OPTIONS]\n"
           "\n"
           "Unified simulator for nonlinear coupled oscillator dynamics (Adler-Kuramoto\n"
           "and Adler-Alonso-Zanette models) on ring and arbitrary graph topologies.\n"
           "\n"
           "MODELS AND TOPOLOGY:\n"
           "  -M, --model <kuramoto|alz>\n"
           "        Coupling nonlinearity equation (default: kuramoto):\n"
           "          kuramoto : d(theta_k)/dt = W_k + Gamma_k*cos(theta_k) + K_k*sum_l A_kl*sin(theta_l - theta_k)\n"
           "          alz      : d(theta_k)/dt = W_k + Gamma_k*cos(theta_k) + K_k*sum_l A_kl*cos(theta_l)\n"
           "  -Z, --topology <ring|graph>\n"
           "        Interaction network topology (default: ring):\n"
           "          ring  : 1D periodic ring with distance range -r <= offset <= r (requires -r)\n"
           "          graph : Arbitrary network defined by adjacency matrix (requires -A)\n"
           "  -A, --adjacency <FILE>\n"
           "        Path to graph adjacency matrix file (N lines of 0/1 characters).\n"
           "\n"
           "INTEGRATION AND OSCILLATOR PARAMETERS:\n"
           "  -N, --oscillators <int>\n"
           "        Number of oscillators N (must be positive).\n"
           "  -T, --time <int>\n"
           "        Total integration time T (must be positive).\n"
           "  -d, --delta <double>\n"
           "        Integration time step delta T (total steps = T / deltaT).\n"
           "  -r, --range <int>\n"
           "        Coupling range on ring topology (must be non-zero).\n"
           "  -w, --W <double>\n"
           "        Natural frequency parameter W (uniform for all oscillators).\n"
           "  -g, --gamma <double>\n"
           "        Self-feedback parameter Gamma (uniform for all oscillators).\n"
           "  -k, --K <double>\n"
           "        Coupling strength K. Sign alternates per node: K_k = (-1)^k * K.\n"
           "      --param-file <FILE>\n"
           "        Load heterogeneous parameters from legacy file (N, T, deltaT, range,\n"
           "        followed by W[N], Gamma[N], K[N], and initial phases theta_0[N]).\n"
           "      --tol <double>\n"
           "        GSL adaptive Runge-Kutta-Fehlberg (RKF45) absolute tolerance (default: 1e-6).\n"
           "\n"
           "OBSERVABLES AND OUTPUT FORMATTING:\n"
           "  -p, --path <PATH>\n"
           "        Directory for output data files (default: current directory \"./\").\n"
           "  -a, --activity <phase|sin|cos>\n"
           "        Activity transform observable computed at each timestep (default: phase):\n"
           "          phase : raw oscillator angle theta_k\n"
           "          sin   : sin(theta_k)\n"
           "          cos   : cos(theta_k)\n"
           "  -b, --binarize <True|False>\n"
           "        Binarize activity by comparing against spatial mean <A>:\n"
           "        outputs 1 if A_k >= <A> (within 1e-6), else 0 (default: False).\n"
           "  -t, --transposed <False|True|Only>\n"
           "        Output layout for space-time matrix (default: False):\n"
           "          False : writes standard activity file (time along rows, oscillators along columns)\n"
           "          True  : writes both standard and transposed activity files\n"
           "          Only  : writes only transposed activity file (oscillators along rows, time along columns)\n"
           "  -x, --transient <int>\n"
           "        Transient timesteps dropped from the start of transposed files (default: 0).\n"
           "  -s, --perturb <True|False>\n"
           "        Perform single-site bit-flip perturbation test on node N/2,\n"
           "        producing corresponding pert_* output files (default: False).\n"
           "\n"
           "INDEPENDENT CONTROL UNITS (PINNED NODES):\n"
           "  -c, --control-units <int>\n"
           "        Number of independent control units (default: 0).\n"
           "  -m, --control-mode <none|influential|absorbant-controls|absorbant-others>\n"
           "        Coupling interaction rule for control units (default: none):\n"
           "          none               : Standard network coupling without control units.\n"
           "          influential        : Control units drive the network, but only non-control\n"
           "                               units receive coupling.\n"
           "          absorbant-controls : Oscillators only couple to control unit neighbours.\n"
           "          absorbant-others   : Oscillators only couple to non-control unit neighbours.\n"
           "  -e, --exclusive <True|False>\n"
           "        Exclude control units from output files and binarization average (default: False).\n"
           "  -u, --cu-source <random|file>\n"
           "        Source for control unit node indices (default: random).\n"
           "  -v, --cu-file <FILE>\n"
           "        File containing control unit indices (required if --cu-source is file).\n"
           "\n"
           "INITIAL CONDITIONS AND SEEDING:\n"
           "  -i, --ic-source <random|file>\n"
           "        Source for initial phase angles in [0, 2*pi) (default: random).\n"
           "  -f, --ic-file <FILE>\n"
           "        File containing N initial phases (required if --ic-source is file).\n"
           "      --seed <uint64>\n"
           "        Random number generator seed for deterministic, reproducible simulations.\n"
           "        A value of 0 seeds from system time (default: 0).\n"
           "\n"
           "INFORMATIONAL:\n"
           "  -h, --help\n"
           "        Display this detailed help manual and exit.\n"
           "  -V, --version\n"
           "        Display program version and exit.\n"
           "\n"
           "EXAMPLES:\n"
           "  1. Standard Kuramoto simulation on a 1D ring:\n"
           "     nco -M kuramoto -Z ring -N 500 -T 1000 -d 1.0 -r 1 -w 2.0 -g 2.0 -k 1.0 -p ./out/\n"
           "\n"
           "  2. Binarized sin-activity space-time matrix with transient drop:\n"
           "     nco -M alz -Z ring -N 200 -T 500 -d 0.1 -r 2 -w 0.4 -g 0.3 -k 0.6 \\\n"
           "         -a sin -b True -t Only -x 100 -p ./out/\n"
           "\n"
           "  3. Complex network with adjacency matrix and perturbation test:\n"
           "     nco -M kuramoto -Z graph -A adj_matrix.dat -N 100 -T 200 -d 0.05 \\\n"
           "         -w 1.0 -g 0.5 -k 0.8 -b True -s True -p ./out/\n"
           "\n"
           "  4. Influential control units with exclusive output:\n"
           "     nco -M kuramoto -Z ring -N 300 -T 500 -d 0.1 -r 2 -w 1.5 -g 1.0 -k 0.8 \\\n"
           "         -c 5 -m influential -e True -b True -p ./out/\n"
           "\n"
           "  5. Fully deterministic reproducible run with fixed seed:\n"
           "     nco -M kuramoto -Z ring -N 50 -T 20 -d 0.1 -r 1 -w 0.4 -g 0.3 -k 0.6 \\\n"
           "         --seed 1234567890 -p ./out/\n"
           "\n"
           "NOTE: Legacy compatibility executables (alz, closed_kuramoto, *_no_input_needed,\n"
           "*_graph, *_control_units, etc.) reproduce exact legacy positional and flag syntaxes.\n";
}

bool parse_bool_arg(const char* text, bool& value) {
    return parse_bool(text != nullptr ? text : "", value);
}

}  // namespace

int run_unified_cli(int argc, char** argv) {
    if (argc == 1) {
        print_usage(std::cout);
        return 0;
    }

    enum {
        OPT_PARAM_FILE = 1000,
        OPT_SEED,
        OPT_TOL
    };

    static option longOptions[] = {
        {"model", required_argument, nullptr, 'M'},
        {"topology", required_argument, nullptr, 'Z'},
        {"adjacency", required_argument, nullptr, 'A'},
        {"oscillators", required_argument, nullptr, 'N'},
        {"time", required_argument, nullptr, 'T'},
        {"delta", required_argument, nullptr, 'd'},
        {"range", required_argument, nullptr, 'r'},
        {"W", required_argument, nullptr, 'w'},
        {"gamma", required_argument, nullptr, 'g'},
        {"K", required_argument, nullptr, 'k'},
        {"path", required_argument, nullptr, 'p'},
        {"activity", required_argument, nullptr, 'a'},
        {"perturb", required_argument, nullptr, 's'},
        {"transposed", required_argument, nullptr, 't'},
        {"transient", required_argument, nullptr, 'x'},
        {"binarize", required_argument, nullptr, 'b'},
        {"control-units", required_argument, nullptr, 'c'},
        {"control-mode", required_argument, nullptr, 'm'},
        {"exclusive", required_argument, nullptr, 'e'},
        {"ic-source", required_argument, nullptr, 'i'},
        {"ic-file", required_argument, nullptr, 'f'},
        {"cu-source", required_argument, nullptr, 'u'},
        {"cu-file", required_argument, nullptr, 'v'},
        {"param-file", required_argument, nullptr, OPT_PARAM_FILE},
        {"parameter-file", required_argument, nullptr, OPT_PARAM_FILE},
        {"seed", required_argument, nullptr, OPT_SEED},
        {"tol", required_argument, nullptr, OPT_TOL},
        {"help", no_argument, nullptr, 'h'},
        {"version", no_argument, nullptr, 'V'},
        {nullptr, 0, nullptr, 0}};

    SimConfig cfg;
    std::string model = "kuramoto";
    std::string topology = "ring";
    std::string controlMode = "none";
    std::string activity = "phase";
    std::string perturb = "False";
    std::string transposed = "False";
    std::string binarize = "False";
    std::string exclusive = "False";
    std::string icSource = "random";
    std::string icFile;
    std::string cuSource = "random";
    std::string cuFile;
    std::string paramFile;

    int optionIndex = 0;
    int current = 0;
    while ((current = getopt_long(argc, argv,
                                  "M:Z:A:m:N:T:d:r:w:g:k:p:a:s:t:x:b:c:e:i:f:u:v:hV",
                                  longOptions, &optionIndex)) != -1) {
        switch (current) {
            case 'M':
                model = optarg;
                break;
            case 'Z':
                topology = optarg;
                break;
            case 'A':
                cfg.adjFile = optarg;
                break;
            case 'N':
                cfg.N = std::atoi(optarg);
                break;
            case 'T':
                cfg.T = std::atoi(optarg);
                break;
            case 'd':
                cfg.deltaT = std::atof(optarg);
                break;
            case 'r':
                cfg.range = std::atoi(optarg);
                break;
            case 'w':
                cfg.W = std::atof(optarg);
                break;
            case 'g':
                cfg.Gamma = std::atof(optarg);
                break;
            case 'k':
                cfg.K = std::atof(optarg);
                break;
            case 'p':
                cfg.path = optarg;
                break;
            case 'a':
                activity = optarg;
                break;
            case 's':
                perturb = optarg;
                break;
            case 't':
                transposed = optarg;
                break;
            case 'x':
                cfg.transient = std::atoi(optarg);
                break;
            case 'b':
                binarize = optarg;
                break;
            case 'c':
                cfg.controlUnitsCount = std::atoi(optarg);
                break;
            case 'm':
                controlMode = optarg;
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
            case OPT_PARAM_FILE:
                paramFile = optarg;
                break;
            case OPT_SEED:
                cfg.seed = static_cast<std::uint64_t>(std::strtoull(optarg, nullptr, 10));
                break;
            case OPT_TOL:
                cfg.absTol = std::atof(optarg);
                break;
            case 'h':
                print_usage(std::cout);
                return 0;
            case 'V':
                std::cout << "nco 1.0\n";
                return 0;
            default:
                print_usage(std::cerr);
                return 1;
        }
    }

    if (!parse_model(model, cfg.model)) {
        std::cerr << "Error: invalid model: " << model << "\n";
        return 1;
    }
    if (topology == "ring") {
        cfg.topology = Topology::Ring;
    } else if (topology == "graph") {
        cfg.topology = Topology::Graph;
    } else {
        std::cerr << "Error: invalid topology: " << topology << "\n";
        return 1;
    }
    if (!parse_control_mode(controlMode, cfg.controlMode)) {
        std::cerr << "Error: invalid control mode: " << controlMode << "\n";
        return 1;
    }
    if (!parse_activity(activity, cfg.activity)) {
        std::cerr << "Error: invalid activity: " << activity << "\n";
        return 1;
    }
    if (!parse_bool_arg(perturb.c_str(), cfg.perturbation)) {
        std::cerr << "Error: invalid perturbation flag: " << perturb << "\n";
        return 1;
    }
    if (!parse_tristate(transposed, cfg.transposed)) {
        std::cerr << "Error: invalid transposed flag: " << transposed << "\n";
        return 1;
    }
    if (!parse_bool_arg(binarize.c_str(), cfg.binarize)) {
        std::cerr << "Error: invalid binarize flag: " << binarize << "\n";
        return 1;
    }
    if (!parse_bool_arg(exclusive.c_str(), cfg.exclusive)) {
        std::cerr << "Error: invalid exclusive flag: " << exclusive << "\n";
        return 1;
    }

    if (cfg.controlUnitsCount > 0 && cfg.controlMode == ControlMode::None) {
        cfg.controlMode = ControlMode::Influential;
    }

    if (icSource == "file") {
        if (icFile.empty()) {
            std::cerr << "Error: -i file requires -f FILE\n";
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
            std::cerr << "Error: -u file requires -v FILE\n";
            return 1;
        }
        cfg.cuFile = cuFile;
    } else if (cuSource != "random") {
        std::cerr << "Error: invalid control-unit source: " << cuSource << "\n";
        return 1;
    }

    if (!paramFile.empty()) {
        std::string error;
        if (!read_legacy_param_file(paramFile, cfg, &error)) {
            std::cerr << "Error: " << error << "\n";
            return 1;
        }
        if (!cfg.Wk.empty()) {
            cfg.W = cfg.Wk.front();
            cfg.Gamma = cfg.Gammak.front();
            cfg.K = cfg.Kk.front();
        }
    }

    if (cfg.topology == Topology::Graph) {
        cfg.naming = OutputNaming::ModernGraph;
        if (cfg.adjFile.empty() && cfg.adjacency.empty()) {
            std::cerr << "Error: graph topology requires -A FILE\n";
            return 1;
        }
    } else if (cfg.controlUnitsCount > 0 || cfg.controlMode != ControlMode::None) {
        cfg.naming = OutputNaming::ModernControl;
    } else {
        cfg.naming = OutputNaming::ModernNoControl;
    }

    return run(cfg);
}

}  // namespace nco
