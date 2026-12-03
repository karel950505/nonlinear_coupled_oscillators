#pragma once

#include "nco/config.hpp"

#include <string>
#include <vector>

namespace nco {

// Periodic nearest neighbours. Order follows the legacy l = N+k-range .. N+k+range
// loop, so summation order is preserved: offsets -range..-1 then +1..+range.
std::vector<std::vector<Neighbor>> build_ring_neighbors(int N, int range);

// Read an N-line 0/1 adjacency matrix. Each '1' becomes a unit-weight neighbour.
// Throws std::runtime_error on I/O or shape errors.
std::vector<std::vector<Neighbor>> read_adjacency(const std::string& path, int N);

}  // namespace nco
