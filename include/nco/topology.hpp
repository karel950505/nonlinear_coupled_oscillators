#pragma once

#include "nco/config.hpp"

#include <string>
#include <vector>
#include <random>
#include <set>
#include <cstdint>

namespace nco {

// Periodic nearest neighbours. Order follows the legacy l = N+k-range .. N+k+range
// loop, so summation order is preserved: offsets -range..-1 then +1..+range.
std::vector<std::vector<Neighbor>> build_ring_neighbors(int N, int range);

// Read an N-line 0/1 adjacency matrix. Each '1' becomes a unit-weight neighbour.
// Throws std::runtime_error on I/O or shape errors.
std::vector<std::vector<Neighbor>> read_adjacency(const std::string& path, int N);

// Random graph generation.
std::mt19937_64 make_rng(std::uint64_t seed);

// Generate an Erdős-Rényi G(N,p) directed graph (each ordered pair k≠l included independently with prob p).
std::vector<std::vector<Neighbor>> generate_er_graph(int N, double p, std::uint64_t seed);

// Generate a Watts-Strogatz small-world graph: start from a k-nearest-neighbor ring (k even, k<N),
// then rewire each edge with probability p. Undirected; both adjacency directions added.
// Throws std::runtime_error if k is not positive, even, or k >= N.
std::vector<std::vector<Neighbor>> generate_ws_graph(int N, int k, double p, std::uint64_t seed);

// Generate a Barabási-Albert scale-free graph: seed with a complete graph of m0=max(2,m) nodes,
// then add N-m nodes each attaching m edges via preferential attachment. Undirected.
// Throws std::runtime_error if m <= 0 or m >= N.
std::vector<std::vector<Neighbor>> generate_ba_graph(int N, int m, std::uint64_t seed);

// Generate a ring rewire graph: start from a nearest-neighbor ring and rewire each edge with probability lambda.
// Undirected; both adjacency directions added. Edge count conserved; lambda=0 yields the pure ring.
// Throws std::runtime_error if N <= 0, range <= 0, 2*range >= N, or lambda ∉ [0,1].
std::vector<std::vector<Neighbor>> generate_ring_rewire_graph(int N, int range, double lambda, std::uint64_t seed);

// Build a random graph according to cfg.graphGenerator; sets cfg.range=1 if it was 0.
std::vector<std::vector<Neighbor>> build_random_graph(const SimConfig& cfg);

// Validate random-generator fields in cfg; returns false with error string if invalid.
bool validate_random_graph(const SimConfig& cfg, std::string* error);

}  // namespace nco
