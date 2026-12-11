#include "nco/analysis.hpp"
#include "nco/config.hpp"
#include "nco/filenames.hpp"
#include "nco/initial_conditions.hpp"
#include "nco/legacy.hpp"
#include "nco/models.hpp"
#include "nco/topology.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

static int failed_assertions = 0;

#define ASSERT_TRUE(expr)                                                      \
    do {                                                                       \
        if (!(expr)) {                                                         \
            std::cerr << "FAIL: " << #expr << " at " << __FILE__ << ":"        \
                      << __LINE__ << "\n";                                     \
            ++failed_assertions;                                               \
        }                                                                      \
    } while (0)

#define ASSERT_EQ(a, b)                                                        \
    do {                                                                       \
        if ((a) != (b)) {                                                      \
            std::cerr << "FAIL: " << #a << " (" << (a) << ") != " << #b        \
                      << " (" << (b) << ") at " << __FILE__ << ":"             \
                      << __LINE__ << "\n";                                     \
            ++failed_assertions;                                               \
        }                                                                      \
    } while (0)

#define ASSERT_NEAR(a, b, eps)                                                 \
    do {                                                                       \
        if (std::fabs((a) - (b)) > (eps)) {                                    \
            std::cerr << "FAIL: |" << #a << " - " << #b << "| ("               \
                      << std::fabs((a) - (b)) << ") > " << #eps << " at "      \
                      << __FILE__ << ":" << __LINE__ << "\n";                 \
            ++failed_assertions;                                               \
        }                                                                      \
    } while (0)

void test_comparative() {
    ASSERT_EQ(nco::comparative(1.0, 1.0, 1e-6), 0);
    ASSERT_EQ(nco::comparative(1.0 + 1e-7, 1.0, 1e-6), 0);
    ASSERT_EQ(nco::comparative(1.0 - 1e-7, 1.0, 1e-6), 0);
    ASSERT_EQ(nco::comparative(1.1, 1.0, 1e-6), 1);
    ASSERT_EQ(nco::comparative(0.9, 1.0, 1e-6), -1);
}

void test_order_parameter() {
    // All in phase -> order parameter == 1
    double sync[4] = {0.5, 0.5, 0.5, 0.5};
    ASSERT_NEAR(nco::order_parameter(sync, 4), 1.0, 1e-12);

    // Equally spaced around unit circle -> order parameter == 0
    double anti[4] = {0.0, M_PI / 2.0, M_PI, 3.0 * M_PI / 2.0};
    ASSERT_NEAR(nco::order_parameter(anti, 4), 0.0, 1e-12);
}

void test_filenames() {
    nco::SimConfig cfg;
    cfg.N = 500;
    cfg.T = 1000;
    cfg.deltaT = 1.0;
    cfg.range = 1;
    cfg.W = 2.0;
    cfg.Gamma = 2.0;
    cfg.K = 1.0;
    cfg.activity = nco::Activity::Phase;
    cfg.path = "./";

    // ModernNoControl
    std::string unpert = nco::modern_filename(cfg, false, false, false);
    ASSERT_EQ(unpert, "./activity_phase_W=2.000000_Gamma=2.000000_K=1.000000_N=500_T=1000_deltaT=1.000000_range=1.dat");

    std::string pert = nco::modern_filename(cfg, true, false, false);
    ASSERT_EQ(pert, "./pert_activity_phase_W=2.000000_Gamma=2.000000_K=1.000000_N=500_T=1000_deltaT=1.000000_range=1.dat");

    std::string trans = nco::modern_filename(cfg, false, true, false);
    ASSERT_EQ(trans, "./transposed_activity_phase_W=2.000000_Gamma=2.000000_K=1.000000_N=500_T=1000_deltaT=1.000000_range=1.dat");

    std::string trans_pert = nco::modern_filename(cfg, true, true, false);
    ASSERT_EQ(trans_pert, "./transposed_pert_activity_phase_W=2.000000_Gamma=2.000000_K=1.000000_N=500_T=1000_deltaT=1.000000_range=1.dat");

    // ModernControl
    cfg.controlUnitsCount = 10;
    std::string cu_name = nco::modern_filename(cfg, false, false, true);
    ASSERT_EQ(cu_name, "./activity_phase_W=2.000000_Gamma=2.000000_K=1.000000_N=500_T=1000_deltaT=1.000000_range=1_IndependentControlUnits=10.dat");

    // ModernGraph
    cfg.activity = nco::Activity::Sin;
    std::string graph_pert_trans = nco::graph_filename(cfg, true, true);
    ASSERT_EQ(graph_pert_trans, "./pert_transposed_activity_sin_W=2.000000_Gamma=2.000000_K=1.000000_N=500_T=1000_deltaT=1.000000_range=1.dat");
}

void test_ring_neighbors() {
    int N = 5;
    int range = 2;
    auto nb = nco::build_ring_neighbors(N, range);
    ASSERT_EQ(nb.size(), 5u);
    for (int k = 0; k < N; ++k) {
        // range=2 gives 4 neighbours (k-2, k-1, k+1, k+2)
        ASSERT_EQ(nb[k].size(), 4u);
        ASSERT_EQ(nb[k][0].index, (k - 2 + N) % N);
        ASSERT_EQ(nb[k][1].index, (k - 1 + N) % N);
        ASSERT_EQ(nb[k][2].index, (k + 1) % N);
        ASSERT_EQ(nb[k][3].index, (k + 2) % N);
        // controlIndex is unwrapped k + offset
        ASSERT_EQ(nb[k][0].controlIndex, k - 2);
        ASSERT_EQ(nb[k][1].controlIndex, k - 1);
        ASSERT_EQ(nb[k][2].controlIndex, k + 1);
        ASSERT_EQ(nb[k][3].controlIndex, k + 2);
    }
}

void test_ring_rewire_graph() {
    // lambda = 0 should produce exactly the same neighbors as build_ring_neighbors
    int N = 5;
    int range = 2;
    double lambda = 0.0;
    auto rewired = nco::generate_ring_rewire_graph(N, range, lambda, 12345u);
    auto ring = nco::build_ring_neighbors(N, range);
    ASSERT_EQ(rewired.size(), ring.size());
    for (int k = 0; k < N; ++k) {
        ASSERT_EQ(rewired[k].size(), ring[k].size());
        for (std::size_t i = 0; i < ring[k].size(); ++i) {
            ASSERT_EQ(rewired[k][i].index, ring[k][i].index);
            ASSERT_EQ(rewired[k][i].controlIndex, ring[k][i].controlIndex);
            ASSERT_EQ(rewired[k][i].weight, ring[k][i].weight);
        }
    }

    // lambda = 1 should produce a randomized graph with the same number of edges (N * range)
    lambda = 1.0;
    auto rand_graph = nco::generate_ring_rewire_graph(N, range, lambda, 12345u);
    int expected_edges = N * range * 2; // each undirected edge counted twice in adjacency list
    int actual_edges = 0;
    for (int k = 0; k < N; ++k) {
        actual_edges += static_cast<int>(rand_graph[k].size());
    }
    ASSERT_EQ(actual_edges, expected_edges);

    // determinism: same seed gives the same graph (compare neighbor by neighbor)
    auto rewired_a = nco::generate_ring_rewire_graph(N, range, 0.5, 9876u);
    auto rewired_b = nco::generate_ring_rewire_graph(N, range, 0.5, 9876u);
    ASSERT_EQ(rewired_a.size(), rewired_b.size());
    for (int k = 0; k < N; ++k) {
        ASSERT_EQ(rewired_a[k].size(), rewired_b[k].size());
        for (std::size_t i = 0; i < rewired_a[k].size(); ++i) {
            ASSERT_EQ(rewired_a[k][i].index, rewired_b[k][i].index);
            ASSERT_EQ(rewired_a[k][i].controlIndex, rewired_b[k][i].controlIndex);
            ASSERT_EQ(rewired_a[k][i].weight, rewired_b[k][i].weight);
        }
    }
}

void test_bit_flip() {
    std::vector<double> state = {1.0, 2.0, 3.0, 4.0, 5.0};
    nco::bit_flip(2, nco::Activity::Sin, state);
    // position 2 should be flipped to asin(0) or asin(1)
    ASSERT_TRUE(state[2] == std::asin(0.0) || state[2] == std::asin(1.0));
    // other positions untouched
    ASSERT_EQ(state[0], 1.0);
    ASSERT_EQ(state[1], 2.0);
    ASSERT_EQ(state[3], 4.0);
    ASSERT_EQ(state[4], 5.0);
}

void test_config_parsers() {
    bool b = false;
    ASSERT_TRUE(nco::parse_bool("True", b));
    ASSERT_TRUE(b);
    ASSERT_TRUE(nco::parse_bool("False", b));
    ASSERT_TRUE(!b);
    ASSERT_TRUE(!nco::parse_bool("invalid", b));

    nco::TriState ts = nco::TriState::False;
    ASSERT_TRUE(nco::parse_tristate("Only", ts));
    ASSERT_TRUE(ts == nco::TriState::Only);
    ASSERT_TRUE(nco::parse_tristate("True", ts));
    ASSERT_TRUE(ts == nco::TriState::True);

    nco::Activity act = nco::Activity::Phase;
    ASSERT_TRUE(nco::parse_activity("sin", act));
    ASSERT_TRUE(act == nco::Activity::Sin);
    ASSERT_TRUE(nco::parse_activity("cos", act));
    ASSERT_TRUE(act == nco::Activity::Cos);
    ASSERT_TRUE(nco::parse_activity("phase", act));
    ASSERT_TRUE(act == nco::Activity::Phase);

    nco::Model mod = nco::Model::Kuramoto;
    ASSERT_TRUE(nco::parse_model("alz", mod));
    ASSERT_TRUE(mod == nco::Model::ALZ);
    ASSERT_TRUE(nco::parse_model("kuramoto", mod));
    ASSERT_TRUE(mod == nco::Model::Kuramoto);

    nco::ControlMode cm = nco::ControlMode::None;
    ASSERT_TRUE(nco::parse_control_mode("Influential", cm));
    ASSERT_TRUE(cm == nco::ControlMode::Influential);
    ASSERT_TRUE(nco::parse_control_mode("absorbant-controls", cm));
    ASSERT_TRUE(cm == nco::ControlMode::AbsorbantControls);
    ASSERT_TRUE(nco::parse_control_mode("absorbant-others", cm));
    ASSERT_TRUE(cm == nco::ControlMode::AbsorbantOthers);
}

void test_new_models() {
    nco::Model model = nco::Model::Kuramoto;
    ASSERT_TRUE(nco::parse_model("sk", model));
    ASSERT_TRUE(model == nco::Model::SakaguchiKuramoto);
    ASSERT_TRUE(nco::parse_model("winfree", model));
    ASSERT_TRUE(model == nco::Model::Winfree);
    ASSERT_TRUE(nco::parse_model("theta", model));
    ASSERT_TRUE(model == nco::Model::ThetaNeuron);
    ASSERT_TRUE(nco::parse_model("sl", model));
    ASSERT_TRUE(model == nco::Model::StuartLandau);
    ASSERT_TRUE(nco::parse_model("fhn", model));
    ASSERT_TRUE(model == nco::Model::FitzHughNagumo);
    ASSERT_TRUE(nco::parse_model("vdp", model));
    ASSERT_TRUE(model == nco::Model::VanDerPol);
    ASSERT_TRUE(nco::parse_model("rossler", model));
    ASSERT_TRUE(model == nco::Model::Rossler);
    ASSERT_TRUE(nco::parse_model("lorenz", model));
    ASSERT_TRUE(model == nco::Model::Lorenz);

    nco::Activity activity = nco::Activity::Phase;
    ASSERT_TRUE(nco::parse_activity("amplitude", activity));
    ASSERT_TRUE(activity == nco::Activity::Amplitude);
    ASSERT_TRUE(nco::parse_activity("real", activity));
    ASSERT_TRUE(activity == nco::Activity::Real);
    ASSERT_TRUE(nco::parse_activity("imag", activity));
    ASSERT_TRUE(activity == nco::Activity::Imag);
    ASSERT_TRUE(nco::parse_activity("v", activity));
    ASSERT_TRUE(activity == nco::Activity::V);
    ASSERT_TRUE(nco::parse_activity("w", activity));
    ASSERT_TRUE(activity == nco::Activity::Recovery);
    ASSERT_TRUE(nco::parse_activity("x", activity));
    ASSERT_TRUE(activity == nco::Activity::X);
    ASSERT_TRUE(nco::parse_activity("y", activity));
    ASSERT_TRUE(activity == nco::Activity::Y);
    ASSERT_TRUE(nco::parse_activity("z", activity));
    ASSERT_TRUE(activity == nco::Activity::Z);

    ASSERT_EQ(nco::state_dimension(nco::Model::Kuramoto), 1);
    ASSERT_EQ(nco::state_dimension(nco::Model::StuartLandau), 2);
    ASSERT_EQ(nco::state_dimension(nco::Model::FitzHughNagumo), 2);
    ASSERT_EQ(nco::state_dimension(nco::Model::Rossler), 3);
    ASSERT_EQ(nco::state_dimension(nco::Model::Lorenz), 3);
}

double rhs_component(nco::SimConfig cfg, const std::vector<double>& state,
                     int component) {
    std::vector<std::vector<nco::Neighbor>> neighbors(
        static_cast<std::size_t>(cfg.N));
    std::vector<char> isControl(static_cast<std::size_t>(cfg.N), 0);
    std::vector<double> derivative(state.size(), 0.0);
    nco::model_rhs(cfg, neighbors, isControl, state.data(), derivative.data());
    return derivative[static_cast<std::size_t>(component)];
}

void test_model_rhs() {
    nco::SimConfig cfg;
    cfg.N = 1;
    cfg.W = 0.3;
    cfg.K = 0.0;
    cfg.Gamma = 0.0;
    cfg.Wk = {cfg.W};
    cfg.Gammak = {cfg.Gamma};
    cfg.Kk = {cfg.K};

    cfg.model = nco::Model::ThetaNeuron;
    cfg.modelParams.thetaPulsePower = 2.0;
    ASSERT_NEAR(rhs_component(cfg, {0.4}, 0),
                1.0 - std::cos(0.4) +
                    (1.0 + std::cos(0.4)) * cfg.W,
                1e-12);

    cfg.model = nco::Model::StuartLandau;
    cfg.modelParams.stuartLandauMu = 0.7;
    {
        const double x = 0.2;
        const double y = -0.3;
        const double r2 = x * x + y * y;
        ASSERT_NEAR(rhs_component(cfg, {x, y}, 0),
                    0.7 * x - cfg.W * y - r2 * x, 1e-12);
        ASSERT_NEAR(rhs_component(cfg, {x, y}, 1),
                    cfg.W * x + 0.7 * y - r2 * y, 1e-12);
    }

    cfg.model = nco::Model::FitzHughNagumo;
    cfg.modelParams.fhnEpsilon = 0.08;
    cfg.modelParams.fhnA = 0.7;
    cfg.modelParams.fhnB = 0.8;
    cfg.modelParams.fhnCurrent = 0.5;
    {
        const double v = 0.1;
        const double w = -0.2;
        ASSERT_NEAR(rhs_component(cfg, {v, w}, 0),
                    v - v * v * v / 3.0 - w + 0.5, 1e-12);
        ASSERT_NEAR(rhs_component(cfg, {v, w}, 1),
                    0.08 * (v + 0.7 - 0.8 * w), 1e-12);
    }

    cfg.model = nco::Model::VanDerPol;
    cfg.modelParams.vdpMu = 1.5;
    {
        const double x = 0.4;
        const double y = -0.1;
        ASSERT_NEAR(rhs_component(cfg, {x, y}, 0), y, 1e-12);
        ASSERT_NEAR(rhs_component(cfg, {x, y}, 1),
                    1.5 * (1.0 - x * x) * y - x, 1e-12);
    }

    cfg.model = nco::Model::Rossler;
    cfg.modelParams.rosslerA = 0.2;
    cfg.modelParams.rosslerB = 0.2;
    cfg.modelParams.rosslerC = 5.7;
    {
        const double x = 0.1;
        const double y = 0.2;
        const double z = 0.3;
        ASSERT_NEAR(rhs_component(cfg, {x, y, z}, 0), -y - z, 1e-12);
        ASSERT_NEAR(rhs_component(cfg, {x, y, z}, 1), x + 0.2 * y, 1e-12);
        ASSERT_NEAR(rhs_component(cfg, {x, y, z}, 2),
                    0.2 + z * (x - 5.7), 1e-12);
    }

    cfg.model = nco::Model::Lorenz;
    cfg.modelParams.lorenzSigma = 10.0;
    cfg.modelParams.lorenzRho = 28.0;
    cfg.modelParams.lorenzBeta = 8.0 / 3.0;
    {
        const double x = 0.1;
        const double y = 0.2;
        const double z = 0.3;
        ASSERT_NEAR(rhs_component(cfg, {x, y, z}, 0), 10.0 * (y - x),
                    1e-12);
        ASSERT_NEAR(rhs_component(cfg, {x, y, z}, 1),
                    x * (28.0 - z) - y, 1e-12);
        ASSERT_NEAR(rhs_component(cfg, {x, y, z}, 2),
                    x * y - (8.0 / 3.0) * z, 1e-12);
    }
}

void test_new_model_filename() {
    nco::SimConfig cfg;
    cfg.model = nco::Model::Rossler;
    cfg.N = 4;
    cfg.T = 1;
    cfg.deltaT = 0.05;
    cfg.range = 1;
    cfg.activity = nco::Activity::X;
    cfg.path = "./";
    ASSERT_EQ(nco::model_filename(cfg, false, false, false),
              "./x_model=rossler_N=4_T=1_deltaT=0.050000_range=1_a=0.200000_b=0.200000_c=5.700000.dat");

    cfg.model = nco::Model::FitzHughNagumo;
    cfg.activity = nco::Activity::V;
    ASSERT_EQ(nco::model_filename(cfg, true, true, false),
              "./transposed_pert_v_model=fitzhugh-nagumo_N=4_T=1_deltaT=0.050000_range=1_epsilon=0.080000_a=0.700000_b=0.800000_I=0.500000.dat");
}

void test_model_validation() {
    nco::SimConfig cfg;
    cfg.model = nco::Model::Lorenz;
    cfg.activity = nco::Activity::X;
    std::string error;
    ASSERT_TRUE(nco::validate_model_config(cfg, &error));

    cfg.activity = nco::Activity::Phase;
    ASSERT_TRUE(!nco::validate_model_config(cfg, &error));

    cfg.model = nco::Model::FitzHughNagumo;
    cfg.activity = nco::Activity::V;
    cfg.Gamma = 1.0;
    ASSERT_TRUE(!nco::validate_model_config(cfg, &error));
}

void test_adjacency_security() {
    // Row too long: extra columns beyond N
    {
        std::ofstream out("adj_too_long.dat");
        out << "01001\n";
        out << "101001\n";  // 6 chars > N=5
        out << "01010\n";
        out << "00101\n";
        out << "10010\n";
        out.close();

        bool threw = false;
        try {
            nco::read_adjacency("adj_too_long.dat", 5);
        } catch (const std::runtime_error&) {
            threw = true;
        }
        ASSERT_TRUE(threw);
        std::remove("adj_too_long.dat");
    }

    // Row too short: missing column
    {
        std::ofstream out("adj_too_short.dat");
        out << "01001\n";
        out << "1010\n";   // 4 chars < N=5
        out << "01010\n";
        out << "00101\n";
        out << "10010\n";
        out.close();

        bool threw = false;
        try {
            nco::read_adjacency("adj_too_short.dat", 5);
        } catch (const std::runtime_error&) {
            threw = true;
        }
        ASSERT_TRUE(threw);
        std::remove("adj_too_short.dat");
    }

    // Invalid character in adjacency
    {
        std::ofstream out("adj_invalid.dat");
        out << "01001\n";
        out << "10X00\n";  // 'X' invalid
        out << "01010\n";
        out << "00101\n";
        out << "10010\n";
        out.close();

        bool threw = false;
        try {
            nco::read_adjacency("adj_invalid.dat", 5);
        } catch (const std::runtime_error&) {
            threw = true;
        }
        ASSERT_TRUE(threw);
        std::remove("adj_invalid.dat");
    }
}

void test_path_normalization() {
    // Empty path defaults to "./"
    nco::SimConfig cfg_empty;
    ASSERT_EQ(nco::modern_filename(cfg_empty, false, false, false),
              "./activity_phase_W=0.000000_Gamma=0.000000_K=0.000000_N=0_T=0_deltaT=0.000000_range=0.dat");

    // Path without trailing slash gets one added
    nco::SimConfig cfg_noslash;
    cfg_noslash.path = "output";
    ASSERT_EQ(nco::modern_filename(cfg_noslash, false, false, false),
              "output/activity_phase_W=0.000000_Gamma=0.000000_K=0.000000_N=0_T=0_deltaT=0.000000_range=0.dat");

    // Path with trailing slash stays consistent
    nco::SimConfig cfg_slash;
    cfg_slash.path = "output/";
    ASSERT_EQ(nco::modern_filename(cfg_slash, false, false, false),
              "output/activity_phase_W=0.000000_Gamma=0.000000_K=0.000000_N=0_T=0_deltaT=0.000000_range=0.dat");
}

void test_mean_phase_edge_cases() {
    // Null pointer returns 0
    ASSERT_EQ(nco::mean_phase(nullptr, 5), 0.0);

    // N <= 0 returns 0
    ASSERT_EQ(nco::mean_phase(nullptr, 0), 0.0);
    ASSERT_EQ(nco::mean_phase(nullptr, -1), 0.0);

    // Single value returns normalized angle
    double single[] = {0.0};
    ASSERT_NEAR(nco::mean_phase(single, 1), 0.0, 1e-12);

    // All zeros returns 0
    double zeros[] = {0.0, 0.0, 0.0};
    ASSERT_NEAR(nco::mean_phase(zeros, 3), 0.0, 1e-12);
}

int main() {
    test_comparative();
    test_order_parameter();
    test_filenames();
    test_ring_neighbors();
    test_bit_flip();
    test_config_parsers();
    test_new_models();
    test_model_rhs();
    test_new_model_filename();
    test_model_validation();
    test_adjacency_security();
    test_path_normalization();
    test_mean_phase_edge_cases();

    if (failed_assertions == 0) {
        std::cout << "All unit tests passed!\n";
        return 0;
    } else {
        std::cerr << failed_assertions << " test assertion(s) failed!\n";
        return 1;
    }
}
