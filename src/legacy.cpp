#include "nco/legacy.hpp"

#include <fstream>
#include <sstream>
#include <vector>

namespace nco {
namespace {

void set_error(std::string* error, const std::string& message) {
    if (error != nullptr) {
        *error = message;
    }
}

}  // namespace

bool read_legacy_param_file(const std::string& path, SimConfig& cfg,
                            std::string* error) {
    std::ifstream input(path);
    if (!input) {
        set_error(error, "cannot open input file: " + path);
        return false;
    }

    int N = 0;
    int T = 0;
    double deltaT = 0.0;
    int range = 0;
    if (!(input >> N >> T >> deltaT >> range)) {
        set_error(error, "invalid header in input file: " + path);
        return false;
    }
    if (N <= 0 || T <= 0 || deltaT <= 0.0 || range <= 0) {
        set_error(error, "non-positive parameter in input file: " + path);
        return false;
    }

    cfg.N = N;
    cfg.T = T;
    cfg.deltaT = deltaT;
    cfg.range = range;
    cfg.Wk.assign(static_cast<std::size_t>(N), 0.0);
    cfg.Gammak.assign(static_cast<std::size_t>(N), 0.0);
    cfg.Kk.assign(static_cast<std::size_t>(N), 0.0);
    cfg.initialState.assign(static_cast<std::size_t>(N), 0.0);

    for (int i = 0; i < N; ++i) {
        if (!(input >> cfg.Wk[static_cast<std::size_t>(i)])) {
            set_error(error, "missing W values in input file: " + path);
            return false;
        }
    }
    for (int i = 0; i < N; ++i) {
        if (!(input >> cfg.Gammak[static_cast<std::size_t>(i)])) {
            set_error(error, "missing Gamma values in input file: " + path);
            return false;
        }
    }
    for (int i = 0; i < N; ++i) {
        if (!(input >> cfg.Kk[static_cast<std::size_t>(i)])) {
            set_error(error, "missing K values in input file: " + path);
            return false;
        }
    }
    for (int i = 0; i < N; ++i) {
        if (!(input >> cfg.initialState[static_cast<std::size_t>(i)])) {
            set_error(error, "missing phases in input file: " + path);
            return false;
        }
    }
    return true;
}

bool read_legacy_graph_file(const std::string& path, SimConfig& cfg,
                            std::string* error) {
    std::ifstream input(path);
    if (!input) {
        set_error(error, "cannot open input file: " + path);
        return false;
    }

    int N = 0;
    int T = 0;
    int transientT = 0;
    double deltaT = 0.0;
    if (!(input >> N >> T >> transientT >> deltaT)) {
        set_error(error, "invalid header in input file: " + path);
        return false;
    }
    if (N <= 0 || T <= 0 || deltaT <= 0.0) {
        set_error(error, "non-positive parameter in input file: " + path);
        return false;
    }

    cfg.N = N;
    cfg.T = T;
    cfg.deltaT = deltaT;
    cfg.range = 1;  // not used by the graph equations or legacy naming
    cfg.model = Model::Kuramoto;
    cfg.topology = Topology::Graph;
    cfg.activity = Activity::Sin;
    cfg.binarize = true;
    cfg.transposed = TriState::True;
    cfg.transient = static_cast<int>(static_cast<double>(transientT) / deltaT);
    cfg.naming = OutputNaming::LegacyGraph;

    cfg.Wk.assign(static_cast<std::size_t>(N), 0.0);
    cfg.Gammak.assign(static_cast<std::size_t>(N), 0.0);
    cfg.Kk.assign(static_cast<std::size_t>(N), 0.0);
    cfg.initialState.assign(static_cast<std::size_t>(N), 0.0);

    for (int i = 0; i < N; ++i) {
        if (!(input >> cfg.Wk[static_cast<std::size_t>(i)])) {
            set_error(error, "missing W values in input file: " + path);
            return false;
        }
    }
    for (int i = 0; i < N; ++i) {
        if (!(input >> cfg.Kk[static_cast<std::size_t>(i)])) {
            set_error(error, "missing K values in input file: " + path);
            return false;
        }
    }

    cfg.adjacency.assign(static_cast<std::size_t>(N), {});
    for (int row = 0; row < N; ++row) {
        for (int column = 0; column < N; ++column) {
            double weight = 0.0;
            if (!(input >> weight)) {
                set_error(error, "missing coupling matrix in input file: " + path);
                return false;
            }
            if (weight != 0.0) {
                cfg.adjacency[static_cast<std::size_t>(row)].push_back(
                    Neighbor{column, weight, column});
            }
        }
    }
    for (int i = 0; i < N; ++i) {
        if (!(input >> cfg.initialState[static_cast<std::size_t>(i)])) {
            set_error(error, "missing phases in input file: " + path);
            return false;
        }
    }
    return true;
}

}  // namespace nco
