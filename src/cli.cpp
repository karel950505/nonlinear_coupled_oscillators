#include "nco/cli.hpp"

#include "nco/config.hpp"
#include "nco/legacy.hpp"
#include "nco/models.hpp"
#include "nco/solver.hpp"

#include <getopt.h>

#include <cerrno>
#include <climits>
#include <cstdlib>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

namespace nco {
namespace {

void print_usage(std::ostream& out) {
    out << "Usage: nco [OPTIONS]\n"
           "\n"
           "Unified simulator for classical coupled oscillator models on ring and\n"
           "arbitrary graph topologies.\n"
           "\n"
           "MODELS AND TOPOLOGY:\n"
           "  -M, --model <name>\n"
           "        Oscillator model (default: kuramoto):\n"
           "          kuramoto          : Adler-Kuramoto phase model\n"
           "          alz               : Adler-Alonso-Zanette phase model\n"
           "          sakaguchi-kuramoto: Kuramoto with phase lag alpha\n"
           "          winfree           : Winfree pulse-coupled phase model\n"
           "          theta-neuron      : Ermentrout-Kopell theta neuron\n"
           "          stuart-landau     : complex amplitude oscillator (2D)\n"
           "          fitzhugh-nagumo   : excitable neuron model (2D)\n"
           "          van-der-pol       : relaxation oscillator (2D)\n"
           "          rossler           : chaotic oscillator (3D)\n"
           "          lorenz            : chaotic oscillator (3D)\n"
           "        Aliases: ck, alonso, sk, theta, qif, sl, fhn, vdp.\n"
            "  -Z, --topology <ring|graph>\n"
            "        Interaction network topology (default: ring):\n"
            "          ring  : 1D periodic ring with distance range -r <= offset <= r (requires -r)\n"
            "          graph : Arbitrary network defined by adjacency matrix (-A) or\n"
            "                  generated internally via -Er/-Ws/-Ba/-Gr flags (implies\n"
            "                  -Z graph, incompatible with -A).\n"
           "  -Gr <lambda>\n"
           "        Gradual ring reconnection: start from the -r nearest-neighbor ring and\n"
           "        rewire each edge with probability lambda in [0,1] (implies -Z graph;\n"
           "        incompatible with -A). lambda=0 is the pure ring; lambda=1 is a\n"
           "        randomized graph with the same edge count. Uses -r as the base ring\n"
           "        range (default 1).\n"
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
           "        Natural frequency / drive W (uniform). For theta-neuron this is eta.\n"
           "  -g, --gamma <double>\n"
           "        Self-feedback Gamma; only Kuramoto/ALZ/Sakaguchi-Kuramoto use it.\n"
           "  -k, --K <double>\n"
           "        Coupling strength K. Kuramoto/ALZ alternate sign; new models do not.\n"
           "      --param-file <FILE>\n"
           "        Load heterogeneous parameters from legacy file (N, T, deltaT, range,\n"
           "        followed by W[N], Gamma[N], K[N], and initial phases theta_0[N]).\n"
           "      --tol <double>\n"
           "        GSL adaptive Runge-Kutta-Fehlberg (RKF45) absolute tolerance (default: 1e-6).\n"
           "\n"
           "OBSERVABLES AND OUTPUT FORMATTING:\n"
           "  -p, --path <PATH>\n"
           "        Directory for output data files (default: current directory \"./\").\n"
           "  -a, --activity <name>  (alias: --observable)\n"
           "        Output observable computed at each timestep. Default depends on model:\n"
           "          phase/sin/cos for phase models and Stuart-Landau\n"
           "          amplitude/real/imag for Stuart-Landau\n"
           "          v/w for FitzHugh-Nagumo\n"
           "          x/y for Van der Pol; x/y/z for Rossler and Lorenz\n"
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
           "        Source for initial state (default: random).\n"
           "  -f, --ic-file <FILE>\n"
           "        File with N * stateDimension values, node-major (required for -i file).\n"
           "  -S, --seed <uint64>\n"
           "        Random number generator seed for deterministic, reproducible simulations.\n"
           "        A value of 0 seeds from system time (default: 0).\n"
           "\n"
           "MODEL-SPECIFIC PARAMETERS:\n"
           "      --phase-lag <alpha>          Sakaguchi-Kuramoto phase lag (default: 0)\n"
           "      --theta-eta <eta>            Theta-neuron excitability (default: 0)\n"
           "      --theta-pulse-power <n>      Theta-neuron pulse power, integer 1..20 (default: 2)\n"
           "      --mu <mu>                    Stuart-Landau bifurcation parameter (default: 1)\n"
           "      --fhn-epsilon <eps>          FitzHugh-Nagumo time-scale (default: 0.08)\n"
           "      --fhn-a <a> --fhn-b <b>      FitzHugh-Nagumo parameters (defaults: 0.7, 0.8)\n"
           "      --fhn-current <I>            FitzHugh-Nagumo input current (default: 0.5)\n"
           "      --vdp-mu <mu>                Van der Pol damping (default: 1)\n"
           "      --rossler-a <a> --rossler-b <b> --rossler-c <c>\n"
           "                                   Rossler parameters (defaults: 0.2, 0.2, 5.7)\n"
           "      --lorenz-sigma <s> --lorenz-rho <r> --lorenz-beta <b>\n"
           "                                   Lorenz parameters (defaults: 10, 28, 8/3)\n"
           "      --model-param <key=value>    Generic model-parameter override\n"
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

bool parse_int_arg(const char* str, int& value) {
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

bool parse_double_arg(const char* str, double& value) {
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

bool apply_model_override(SimConfig& cfg, const std::string& key, double value,
                          std::string& error) {
    ModelParameters& p = cfg.modelParams;
    if (key == "alpha" && cfg.model == Model::SakaguchiKuramoto) {
        p.phaseLag = value;
        return true;
    }
    if ((key == "pulse" || key == "pulse-power") &&
        cfg.model == Model::ThetaNeuron) {
        p.thetaPulsePower = value;
        return true;
    }
    if (key == "mu" && cfg.model == Model::StuartLandau) {
        p.stuartLandauMu = value;
        return true;
    }
    if (key == "epsilon" && cfg.model == Model::FitzHughNagumo) {
        p.fhnEpsilon = value;
        return true;
    }
    if (key == "a" && cfg.model == Model::FitzHughNagumo) {
        p.fhnA = value;
        return true;
    }
    if (key == "b" && cfg.model == Model::FitzHughNagumo) {
        p.fhnB = value;
        return true;
    }
    if ((key == "I" || key == "current") &&
        cfg.model == Model::FitzHughNagumo) {
        p.fhnCurrent = value;
        return true;
    }
    if (key == "mu" && cfg.model == Model::VanDerPol) {
        p.vdpMu = value;
        return true;
    }
    if (key == "a" && cfg.model == Model::Rossler) {
        p.rosslerA = value;
        return true;
    }
    if (key == "b" && cfg.model == Model::Rossler) {
        p.rosslerB = value;
        return true;
    }
    if (key == "c" && cfg.model == Model::Rossler) {
        p.rosslerC = value;
        return true;
    }
    if (key == "sigma" && cfg.model == Model::Lorenz) {
        p.lorenzSigma = value;
        return true;
    }
    if (key == "rho" && cfg.model == Model::Lorenz) {
        p.lorenzRho = value;
        return true;
    }
    if (key == "beta" && cfg.model == Model::Lorenz) {
        p.lorenzBeta = value;
        return true;
    }
    error = "model parameter '" + key + "' is not valid for model '" +
            to_string(cfg.model) + "'";
    return false;
}

bool parse_model_override(const std::string& text, std::string& key,
                          double& value) {
    const std::size_t separator = text.find('=');
    if (separator == std::string::npos || separator == 0) {
        return false;
    }
    key = text.substr(0, separator);
    const std::string number = text.substr(separator + 1);
    char* end = nullptr;
    value = std::strtod(number.c_str(), &end);
    return end != nullptr && *end == '\0';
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
        OPT_TOL,
        OPT_PHASE_LAG,
        OPT_THETA_ETA,
        OPT_THETA_PULSE,
        OPT_SL_MU,
        OPT_FHN_EPSILON,
        OPT_FHN_A,
        OPT_FHN_B,
        OPT_FHN_CURRENT,
        OPT_VDP_MU,
        OPT_ROSSLER_A,
        OPT_ROSSLER_B,
        OPT_ROSSLER_C,
        OPT_LORENZ_SIGMA,
        OPT_LORENZ_RHO,
        OPT_LORENZ_BETA,
        OPT_MODEL_PARAM,
        OPT_ER,
        OPT_BA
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
        {"observable", required_argument, nullptr, 'a'},
        {"phase-lag", required_argument, nullptr, OPT_PHASE_LAG},
        {"theta-eta", required_argument, nullptr, OPT_THETA_ETA},
        {"theta-pulse-power", required_argument, nullptr, OPT_THETA_PULSE},
        {"mu", required_argument, nullptr, OPT_SL_MU},
        {"fhn-epsilon", required_argument, nullptr, OPT_FHN_EPSILON},
        {"fhn-a", required_argument, nullptr, OPT_FHN_A},
        {"fhn-b", required_argument, nullptr, OPT_FHN_B},
        {"fhn-current", required_argument, nullptr, OPT_FHN_CURRENT},
        {"vdp-mu", required_argument, nullptr, OPT_VDP_MU},
        {"rossler-a", required_argument, nullptr, OPT_ROSSLER_A},
        {"rossler-b", required_argument, nullptr, OPT_ROSSLER_B},
        {"rossler-c", required_argument, nullptr, OPT_ROSSLER_C},
        {"lorenz-sigma", required_argument, nullptr, OPT_LORENZ_SIGMA},
        {"lorenz-rho", required_argument, nullptr, OPT_LORENZ_RHO},
        {"lorenz-beta", required_argument, nullptr, OPT_LORENZ_BETA},
         {"model-param", required_argument, nullptr, OPT_MODEL_PARAM},
         {"er", required_argument, nullptr, OPT_ER},
         {"ba", required_argument, nullptr, OPT_BA},
         {"help", no_argument, nullptr, 'h'},
        {"version", no_argument, nullptr, 'V'},
        {nullptr, 0, nullptr, 0}};

    SimConfig cfg;
    std::string model = "kuramoto";
    std::string topology = "ring";
    std::string controlMode = "none";
    std::string activity;
    std::string perturb = "False";
    std::string transposed = "False";
    std::string binarize = "False";
    std::string exclusive = "False";
    std::string icSource = "random";
    std::string icFile;
    std::string cuSource = "random";
    std::string cuFile;
    std::string paramFile;
    std::vector<std::pair<std::string, double>> modelOverrides;

    int optionIndex = 0;
    int current = 0;

    // ----- Preprocess generator flags -Er, -Ws, -Ba -----
    // Strip these flags (and their arguments) from argv so that getopt_long
    // does not treat them as unknown options.  The remaining arguments keep their
    // relative order and are passed to getopt_long.
    int write = 1; // argv[0] = program name stays at index 0
    int i = 1;
    while (i < argc) {
        std::string tok = argv[i];
        if (tok == "-Er") {
            if (i + 1 >= argc) {
                std::cerr << "Error: -Er requires a probability argument\n";
                return 1;
            }
            if (cfg.graphGenerator != GraphGenerator::None) {
                std::cerr << "Error: cannot combine -Er with another graph generator flag\n";
                return 1;
            }
            cfg.erProbability = std::strtod(argv[i + 1], nullptr);
            cfg.graphGenerator = GraphGenerator::ErdosRenyi;
            i += 2; // skip "-Er" and its probability
            continue;
        } else if (tok == "-Ws") {
            if (i + 2 >= argc) {
                std::cerr << "Error: -Ws requires k and p arguments\n";
                return 1;
            }
            if (cfg.graphGenerator != GraphGenerator::None) {
                std::cerr << "Error: cannot combine -Ws with another graph generator flag\n";
                return 1;
            }
            cfg.wsK = std::strtol(argv[i + 1], nullptr, 10);
            cfg.wsRewireProbability = std::strtod(argv[i + 2], nullptr);
            cfg.graphGenerator = GraphGenerator::WattsStrogatz;
            i += 3; // skip "-Ws", k, p
            continue;
        } else if (tok == "-Ba") {
            if (i + 1 >= argc) {
                std::cerr << "Error: -Ba requires an m argument\n";
                return 1;
            }
            if (cfg.graphGenerator != GraphGenerator::None) {
                std::cerr << "Error: cannot combine -Ba with another graph generator flag\n";
                return 1;
            }
            cfg.baM = std::strtol(argv[i + 1], nullptr, 10);
            cfg.graphGenerator = GraphGenerator::BarabasiAlbert;
            i += 2; // skip "-Ba" and its m
            continue;
        } else if (tok == "-Gr") {
            if (i + 1 >= argc) {
                std::cerr << "Error: -Gr requires a probability argument\n";
                return 1;
            }
            if (cfg.graphGenerator != GraphGenerator::None) {
                std::cerr << "Error: cannot combine -Gr with another graph generator flag\n";
                return 1;
            }
            cfg.ringRewireProbability = std::strtod(argv[i + 1], nullptr);
            cfg.graphGenerator = GraphGenerator::RingRewire;
            i += 2; // skip "-Gr" and its lambda
            continue;
        } else if (tok == "--er") {
            if (i + 1 >= argc) {
                std::cerr << "Error: --er requires a probability argument\n";
                return 1;
            }
            if (cfg.graphGenerator != GraphGenerator::None) {
                std::cerr << "Error: cannot combine --er with another graph generator flag\n";
                return 1;
            }
            cfg.erProbability = std::strtod(argv[i + 1], nullptr);
            cfg.graphGenerator = GraphGenerator::ErdosRenyi;
            i += 2;
            continue;
        } else if (tok == "--ba") {
            if (i + 1 >= argc) {
                std::cerr << "Error: --ba requires an m argument\n";
                return 1;
            }
            if (cfg.graphGenerator != GraphGenerator::None) {
                std::cerr << "Error: cannot combine --ba with another graph generator flag\n";
                return 1;
            }
            cfg.baM = std::strtol(argv[i + 1], nullptr, 10);
            cfg.graphGenerator = GraphGenerator::BarabasiAlbert;
            i += 2;
            continue;
        } else if (tok == "--ws") {
            // long form not fully supported; just skip
            ++i;
            continue;
        }
        // keep this argument
        argv[write++] = argv[i];
        ++i;
    }
    argc = write;
    argv[argc] = nullptr; // terminate the new argv

    while ((current = getopt_long(argc, argv,
                                  "M:Z:A:m:N:T:d:r:w:g:k:p:a:s:t:x:b:c:e:i:f:u:v:S:hV",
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
                if (!parse_int_arg(optarg, cfg.N)) {
                    std::cerr << "Error: invalid integer for -N: " << optarg << "\n";
                    return 1;
                }
                break;
            case 'T':
                if (!parse_int_arg(optarg, cfg.T)) {
                    std::cerr << "Error: invalid integer for -T: " << optarg << "\n";
                    return 1;
                }
                break;
            case 'd':
                if (!parse_double_arg(optarg, cfg.deltaT)) {
                    std::cerr << "Error: invalid double for -d: " << optarg << "\n";
                    return 1;
                }
                break;
            case 'r':
                if (!parse_int_arg(optarg, cfg.range)) {
                    std::cerr << "Error: invalid integer for -r: " << optarg << "\n";
                    return 1;
                }
                break;
            case 'w':
                if (!parse_double_arg(optarg, cfg.W)) {
                    std::cerr << "Error: invalid double for -w: " << optarg << "\n";
                    return 1;
                }
                break;
            case 'g':
                if (!parse_double_arg(optarg, cfg.Gamma)) {
                    std::cerr << "Error: invalid double for -g: " << optarg << "\n";
                    return 1;
                }
                break;
            case 'k':
                if (!parse_double_arg(optarg, cfg.K)) {
                    std::cerr << "Error: invalid double for -k: " << optarg << "\n";
                    return 1;
                }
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
                if (!parse_int_arg(optarg, cfg.transient)) {
                    std::cerr << "Error: invalid integer for -x: " << optarg << "\n";
                    return 1;
                }
                break;
            case 'b':
                binarize = optarg;
                break;
            case 'c':
                if (!parse_int_arg(optarg, cfg.controlUnitsCount)) {
                    std::cerr << "Error: invalid integer for -c: " << optarg << "\n";
                    return 1;
                }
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
            case 'S':
                cfg.seed = static_cast<std::uint64_t>(std::strtoull(optarg, nullptr, 10));
                break;
            case OPT_TOL:
                if (!parse_double_arg(optarg, cfg.absTol)) {
                    std::cerr << "Error: invalid double for --tol: " << optarg << "\n";
                    return 1;
                }
                break;
            case OPT_PHASE_LAG:
                if (!parse_double_arg(optarg, cfg.modelParams.phaseLag)) {
                    std::cerr << "Error: invalid double for --phase-lag: " << optarg << "\n";
                    return 1;
                }
                break;
            case OPT_THETA_ETA:
                if (!parse_double_arg(optarg, cfg.W)) {
                    std::cerr << "Error: invalid double for --theta-eta: " << optarg << "\n";
                    return 1;
                }
                break;
            case OPT_THETA_PULSE:
                if (!parse_double_arg(optarg, cfg.modelParams.thetaPulsePower)) {
                    std::cerr << "Error: invalid double for --theta-pulse-power: " << optarg << "\n";
                    return 1;
                }
                break;
            case OPT_SL_MU:
                if (!parse_double_arg(optarg, cfg.modelParams.stuartLandauMu)) {
                    std::cerr << "Error: invalid double for --mu: " << optarg << "\n";
                    return 1;
                }
                break;
            case OPT_FHN_EPSILON:
                if (!parse_double_arg(optarg, cfg.modelParams.fhnEpsilon)) {
                    std::cerr << "Error: invalid double for --fhn-epsilon: " << optarg << "\n";
                    return 1;
                }
                break;
            case OPT_FHN_A:
                if (!parse_double_arg(optarg, cfg.modelParams.fhnA)) {
                    std::cerr << "Error: invalid double for --fhn-a: " << optarg << "\n";
                    return 1;
                }
                break;
            case OPT_FHN_B:
                if (!parse_double_arg(optarg, cfg.modelParams.fhnB)) {
                    std::cerr << "Error: invalid double for --fhn-b: " << optarg << "\n";
                    return 1;
                }
                break;
            case OPT_FHN_CURRENT:
                if (!parse_double_arg(optarg, cfg.modelParams.fhnCurrent)) {
                    std::cerr << "Error: invalid double for --fhn-current: " << optarg << "\n";
                    return 1;
                }
                break;
            case OPT_VDP_MU:
                if (!parse_double_arg(optarg, cfg.modelParams.vdpMu)) {
                    std::cerr << "Error: invalid double for --vdp-mu: " << optarg << "\n";
                    return 1;
                }
                break;
            case OPT_ROSSLER_A:
                if (!parse_double_arg(optarg, cfg.modelParams.rosslerA)) {
                    std::cerr << "Error: invalid double for --rossler-a: " << optarg << "\n";
                    return 1;
                }
                break;
            case OPT_ROSSLER_B:
                if (!parse_double_arg(optarg, cfg.modelParams.rosslerB)) {
                    std::cerr << "Error: invalid double for --rossler-b: " << optarg << "\n";
                    return 1;
                }
                break;
            case OPT_ROSSLER_C:
                if (!parse_double_arg(optarg, cfg.modelParams.rosslerC)) {
                    std::cerr << "Error: invalid double for --rossler-c: " << optarg << "\n";
                    return 1;
                }
                break;
            case OPT_LORENZ_SIGMA:
                if (!parse_double_arg(optarg, cfg.modelParams.lorenzSigma)) {
                    std::cerr << "Error: invalid double for --lorenz-sigma: " << optarg << "\n";
                    return 1;
                }
                break;
            case OPT_LORENZ_RHO:
                if (!parse_double_arg(optarg, cfg.modelParams.lorenzRho)) {
                    std::cerr << "Error: invalid double for --lorenz-rho: " << optarg << "\n";
                    return 1;
                }
                break;
            case OPT_LORENZ_BETA:
                if (!parse_double_arg(optarg, cfg.modelParams.lorenzBeta)) {
                    std::cerr << "Error: invalid double for --lorenz-beta: " << optarg << "\n";
                    return 1;
                }
                break;
            case OPT_MODEL_PARAM: {
                std::string key;
                double value = 0.0;
                if (!parse_model_override(optarg, key, value)) {
                    std::cerr << "Error: invalid --model-param (expected "
                                 "key=value): "
                              << optarg << "\n";
                    return 1;
                }
                modelOverrides.emplace_back(key, value);
                break;
            }
            case 'h':
                print_usage(std::cout);
                return 0;
            case 'V':
#ifdef NCO_VERSION_STRING
                std::cout << "nco " << NCO_VERSION_STRING << "\n";
#else
                std::cout << "nco 1.0.0\n";
#endif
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
    if (activity.empty()) {
        activity = default_observable_name(cfg.model);
    }
    for (const auto& override : modelOverrides) {
        std::string error;
        if (!apply_model_override(cfg, override.first, override.second, error)) {
            std::cerr << "Error: " << error << "\n";
            return 1;
        }
    }
    if (topology == "ring") {
        cfg.topology = Topology::Ring;
    } else if (topology == "graph") {
        cfg.topology = Topology::Graph;
    } else {
        std::cerr << "Error: invalid topology: " << topology << "\n";
        return 1;
    }

    // If a random-graph generator was selected, force graph topology and modern naming.
    if (cfg.graphGenerator != GraphGenerator::None) {
        cfg.topology = Topology::Graph;
        cfg.naming = OutputNaming::ModernGraph;
        if (cfg.range == 0) cfg.range = 1;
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
        if (cfg.adjFile.empty() && cfg.adjacency.empty() && cfg.graphGenerator == GraphGenerator::None) {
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
