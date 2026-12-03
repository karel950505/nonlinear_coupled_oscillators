#include "nco/analysis.hpp"
#include "nco/config.hpp"
#include "nco/filenames.hpp"
#include "nco/initial_conditions.hpp"
#include "nco/legacy.hpp"
#include "nco/topology.hpp"

#include <cmath>
#include <cstdlib>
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

int main() {
    test_comparative();
    test_order_parameter();
    test_filenames();
    test_ring_neighbors();
    test_bit_flip();
    test_config_parsers();

    if (failed_assertions == 0) {
        std::cout << "All unit tests passed!\n";
        return 0;
    } else {
        std::cerr << failed_assertions << " test assertion(s) failed!\n";
        return 1;
    }
}
