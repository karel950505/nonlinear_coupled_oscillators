#include "nco/topology.hpp"

#include <fstream>
#include <stdexcept>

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

}  // namespace nco
