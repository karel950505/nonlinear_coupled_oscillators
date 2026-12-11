#include "nco/topology.hpp"

#include <fstream>
#include <stdexcept>
#include <random>
#include <set>
#include <climits>
#include <cmath>
#include <ctime>

namespace nco {

std::vector<std::vector<Neighbor>> build_ring_neighbors(int N, int range) {
    std::vector<std::vector<Neighbor>> neighbors(static_cast<std::size_t>(N));
    for (int k = 0; k < N; ++k) {
        // Match the legacy l = N+k-range .. N+k+range loop order.
        for (int offset = -range; offset <= range; ++offset) {
            if (offset == 0) {
                continue;
            }
            int l = k + offset;
            l %= N;
            if (l < 0) {
                l += N;
            }
            // The legacy control solvers test IsInList(l-N) against the
            // unwrapped index k+offset, not the wrapped node label.
            neighbors[static_cast<std::size_t>(k)].push_back(
                Neighbor{l, 1.0, k + offset});
        }
    }
    return neighbors;
}

std::vector<std::vector<Neighbor>> read_adjacency(const std::string& path, int N) {
    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error("cannot open adjacency file: " + path);
    }

    std::vector<std::vector<Neighbor>> neighbors(static_cast<std::size_t>(N));
    std::string line;
    int row = 0;
    while (row < N && std::getline(input, line)) {
        int column = 0;
        for (char raw : line) {
            if (raw == ' ' || raw == '\t' || raw == '\r') {
                continue;
            }
            if (raw != '0' && raw != '1') {
                throw std::runtime_error("invalid adjacency character in " + path);
            }
            if (column >= N) {
                throw std::runtime_error("adjacency row too long in " + path);
            }
            if (raw == '1') {
                neighbors[static_cast<std::size_t>(row)].push_back(
                    Neighbor{column, 1.0, column});
            }
            ++column;
        }
        if (column != N) {
            throw std::runtime_error(column < N ? "adjacency row too short in " + path
                                                : "adjacency row too long in " + path);
        }
        ++row;
    }
    if (row != N) {
        throw std::runtime_error("adjacency file has too few rows: " + path);
    }
    return neighbors;
}

// ---------------------------------------------------------------------------
// RNG helper: seed == 0 uses clock + random_device for nondeterministic but
// reproducible runs when a nonzero seed is supplied.
std::mt19937_64 make_rng(std::uint64_t seed) {
    if (seed == 0) {
        std::mt19937_64::result_type r1 = static_cast<std::mt19937_64::result_type>(std::time(nullptr));
        std::random_device rd;
        std::mt19937_64::result_type r2 = static_cast<std::mt19937_64::result_type>(rd());
        seed = (r1 << 32) ^ r2;
    }
    return std::mt19937_64(seed);
}

// 53-bit exact uniform in [0,1) using the top bits of the 64‑bit engine.
double uniform01(std::mt19937_64& rng) {
    return (rng() >> 11) * (1.0 / 9007199254740992.0); // 2^53
}

// Unbiased integer in [0,n) via rejection sampling on the 64‑bit engine.
int uniform_index(std::mt19937_64& rng, int n) {
    if (n <= 0) return 0;
    if (n == 1) return 0;
    const uint64_t limit = UINT64_MAX - (UINT64_MAX % n);
    uint64_t r;
    do {
        r = rng();
    } while (r >= limit);
    return static_cast<int>(r % n);
}

// ---------------------------------------------------------------------------
// Erdős‑Rényi G(N,p) directed graph: each ordered pair k≠l included independently
// with probability p. No self‑loops.
std::vector<std::vector<Neighbor>> generate_er_graph(int N, double p, std::uint64_t seed) {
    auto rng = make_rng(seed);
    std::vector<std::vector<Neighbor>> neighbors(static_cast<std::size_t>(N));
    for (int k = 0; k < N; ++k) {
        for (int l = 0; l < N; ++l) {
            if (k == l) continue;
            if (uniform01(rng) < p) {
                neighbors[static_cast<std::size_t>(k)].push_back(Neighbor{l, 1.0, l});
            }
        }
    }
    return neighbors;
}

// ---------------------------------------------------------------------------
// Watts‑Strogatz small‑world graph:
//   • start from a k‑nearest‑neighbor ring (k even, k < N)
//   • rewire each original edge with probability p
//   • undirected: both adjacency directions are added/maintained.
std::vector<std::vector<Neighbor>> generate_ws_graph(int N, int k, double p, std::uint64_t seed) {
    if (k <= 0 || k % 2 != 0 || k >= N) {
        throw std::runtime_error("invalid Watts-Strogatz parameters: k must be positive, even, and < N");
    }
    auto rng = make_rng(seed);
    std::vector<std::set<int>> adj(static_cast<std::size_t>(N));
    // Initialise ring: each node i connects to i±1, i±2, …, i±k/2 (mod N)
    int half = k / 2;
    for (int i = 0; i < N; ++i) {
        for (int j = 1; j <= half; ++j) {
            int target = (i + j) % N;
            if (target != i) {
                adj[static_cast<std::size_t>(i)].insert(target);
                adj[static_cast<std::size_t>(target)].insert(i);
            }
        }
    }
    // Rewire each original edge with probability p
    for (int i = 0; i < N; ++i) {
        for (int j = 1; j <= half; ++j) {
            int old = (i + j) % N;
            if (adj[static_cast<std::size_t>(i)].count(old) == 0) continue; // edge already removed
            if (uniform01(rng) < p) {
                // candidate list: nodes w ≠ i, w ≠ old, and w not already a neighbour of i
                std::vector<int> candidates;
                for (int w = 0; w < N; ++w) {
                    if (w == i || w == old) continue;
                    if (adj[static_cast<std::size_t>(i)].count(w) == 0) {
                        candidates.push_back(w);
                    }
                }
                if (!candidates.empty()) {
                    int idx = uniform_index(rng, static_cast<int>(candidates.size()));
                    int w = candidates[idx];
                    // remove old edge both ways
                    adj[static_cast<std::size_t>(i)].erase(old);
                    adj[static_cast<std::size_t>(old)].erase(i);
                    // add new edge both ways
                    adj[static_cast<std::size_t>(i)].insert(w);
                    adj[static_cast<std::size_t>(w)].insert(i);
                }
            }
        }
    }
    // Convert sets to sorted neighbour lists (set iterates ascending → deterministic)
    std::vector<std::vector<Neighbor>> neighbors(static_cast<std::size_t>(N));
    for (int i = 0; i < N; ++i) {
        for (int w : adj[static_cast<std::size_t>(i)]) {
            neighbors[static_cast<std::size_t>(i)].push_back(Neighbor{w, 1.0, w});
        }
    }
    return neighbors;
}

// ---------------------------------------------------------------------------
// Barabási‑Albert scale‑free graph:
//   • seed with a complete graph of m0 = max(2, m) nodes
//   • for each new node v = m0 … N‑1 attach m edges via preferential attachment
//   • undirected: both directions added.
std::vector<std::vector<Neighbor>> generate_ba_graph(int N, int m, std::uint64_t seed) {
    if (m <= 0 || m >= N) {
        throw std::runtime_error("invalid Barabási-Albert parameters: m must satisfy 1 <= m < N");
    }
    auto rng = make_rng(seed);
    int m0 = std::max(2, m);
    if (N <= m0) {
        throw std::runtime_error("Barabási-Albert requires N > m0");
    }
    std::vector<std::set<int>> adj(static_cast<std::size_t>(N));
    // Seed: complete graph among nodes 0 … m0‑1
    for (int i = 0; i < m0; ++i) {
        for (int j = i + 1; j < m0; ++j) {
            adj[static_cast<std::size_t>(i)].insert(j);
            adj[static_cast<std::size_t>(j)].insert(i);
        }
    }
    // Target list for preferential attachment: each existing node appears degree‑many times.
    // Initially every seed node has degree m0‑1.
    std::vector<int> targets;
    for (int i = 0; i < m0; ++i) {
        for (int c = 0; c < m0 - 1; ++c) {
            targets.push_back(i);
        }
    }
    // Add new nodes one by one
    for (int v = m0; v < N; ++v) {
        std::set<int> chosen;
        while (static_cast<int>(chosen.size()) < m) {
            if (targets.empty()) {
                // fallback: uniform from existing nodes not yet chosen
                std::vector<int> avail;
                for (int x = 0; x < v; ++x) {
                    if (chosen.find(x) == chosen.end()) avail.push_back(x);
                }
                if (avail.empty()) break; // should not happen
                int idx = uniform_index(rng, static_cast<int>(avail.size()));
                chosen.insert(avail[idx]);
            } else {
                int idx = uniform_index(rng, static_cast<int>(targets.size()));
                int c = targets[idx];
                // swap‑with‑last pop to keep the vector deterministic
                std::swap(targets[idx], targets.back());
                targets.pop_back();
                chosen.insert(c);
            }
        }
        // attach edges v‑c for each chosen c
        for (int c : chosen) {
            adj[static_cast<std::size_t>(v)].insert(c);
            adj[static_cast<std::size_t>(c)].insert(v);
            // increase the chosen node’s degree: record one extra entry in targets
            targets.push_back(c);
        }
        // new node v now has degree m
        for (int i = 0; i < m; ++i) {
            targets.push_back(v);
        }
    }
    // Convert sets to sorted neighbour lists
    std::vector<std::vector<Neighbor>> neighbors(static_cast<std::size_t>(N));
    for (int i = 0; i < N; ++i) {
        for (int w : adj[static_cast<std::size_t>(i)]) {
            neighbors[static_cast<std::size_t>(i)].push_back(Neighbor{w, 1.0, w});
        }
    }
    return neighbors;
}

// ---------------------------------------------------------------------------
// Gradual ring reconnection: start from the -r nearest-neighbor ring and rewire
// each edge with probability lambda.
//   - lambda = 0 returns build_ring_neighbors() exactly.
//   - lambda = 1 returns a randomized graph with the same edge count (N * range).
//   - Intermediate lambda performs Watts-Strogatz-style rewiring with K = 2*range.
std::vector<std::vector<Neighbor>> generate_ring_rewire_graph(int N, int range, double lambda, std::uint64_t seed) {
    if (lambda <= 0.0) {
        return build_ring_neighbors(N, range);
    }
    return generate_ws_graph(N, 2 * range, lambda, seed);
}
// ---------------------------------------------------------------------------
// Dispatch according to cfg.graphGenerator.
std::vector<std::vector<Neighbor>> build_random_graph(const SimConfig& cfg) {
    std::vector<std::vector<Neighbor>> neighbors;
    switch (cfg.graphGenerator) {
        case GraphGenerator::ErdosRenyi:
            neighbors = generate_er_graph(static_cast<int>(cfg.N), cfg.erProbability, cfg.seed);
            break;
        case GraphGenerator::WattsStrogatz:
            neighbors = generate_ws_graph(static_cast<int>(cfg.N), cfg.wsK, cfg.wsRewireProbability, cfg.seed);
            break;
        case GraphGenerator::BarabasiAlbert:
            neighbors = generate_ba_graph(static_cast<int>(cfg.N), cfg.baM, cfg.seed);
            break;
        case GraphGenerator::RingRewire: {
            neighbors = generate_ring_rewire_graph(static_cast<int>(cfg.N), cfg.range, cfg.ringRewireProbability, cfg.seed);
            break;
        }
        default:
            throw std::runtime_error("no random graph generator selected");
    }
    return neighbors;
}

// ---------------------------------------------------------------------------
// Validate the random‑graph fields stored in cfg. Returns false with an error
// string if the configuration is invalid; leaves *error empty on success.
bool validate_random_graph(const SimConfig& cfg, std::string* error) {
    if (cfg.graphGenerator == GraphGenerator::None) {
        if (error) *error = "no random graph generator selected";
        return false;
    }
    // Mutual exclusivity with an explicitly supplied adjacency file
    if (!cfg.adjFile.empty()) {
        if (error) *error = "random graph generation cannot be combined with -A/--adjacency";
        return false;
    }
    // Must be graph topology
    if (cfg.topology != Topology::Graph) {
        if (error) *error = "random graph generation requires graph topology";
        return false;
    }
    switch (cfg.graphGenerator) {
        case GraphGenerator::ErdosRenyi: {
            double p = cfg.erProbability;
            if (p < 0.0 || p > 1.0) {
                if (error) *error = "ER probability p must be in [0,1]";
                return false;
            }
            break;
        }
        case GraphGenerator::WattsStrogatz: {
            int k = cfg.wsK;
            double p = cfg.wsRewireProbability;
            if (k <= 0 || k % 2 != 0 || k >= static_cast<int>(cfg.N)) {
                if (error) *error = "WS: k must be positive, even, and < N";
                return false;
            }
            if (p < 0.0 || p > 1.0) {
                if (error) *error = "WS rewire probability p must be in [0,1]";
                return false;
            }
            break;
        }
        case GraphGenerator::BarabasiAlbert: {
            int m = cfg.baM;
            if (m <= 0 || m >= static_cast<int>(cfg.N)) {
                if (error) *error = "BA: m must satisfy 1 <= m < N";
                return false;
            }
            break;
        }
        case GraphGenerator::RingRewire: {
            int r = cfg.range;
            double lambda = cfg.ringRewireProbability;
            if (r <= 0) {
                if (error) *error = "ring rewire: range must be positive";
                return false;
            }
            if (2 * r >= static_cast<int>(cfg.N)) {
                if (error) *error = "ring rewire: range must satisfy 2*range < N";
                return false;
            }
            if (!std::isfinite(lambda) || lambda < 0.0 || lambda > 1.0) {
                if (error) *error = "ring rewire probability lambda must be in [0,1]";
                return false;
            }
            break;
        }
    }
    if (error) *error = "";
    return true;
}

// ---------------------------------------------------------------------------
// Seed the RNG used by the random‑graph generators.  seed == 0 uses the clock.
}  // namespace nco