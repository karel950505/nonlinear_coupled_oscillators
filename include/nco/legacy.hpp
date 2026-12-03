#pragma once

#include "nco/config.hpp"

#include <string>

namespace nco {

// Legacy `alz` / `closed_kuramoto` input:
//   N T deltaT range
//   N x W, N x Gamma, N x K, N x phases
bool read_legacy_param_file(const std::string& path, SimConfig& cfg,
                            std::string* error = nullptr);

// Legacy `kuramoto_random_graph` input:
//   N T transientT deltaT
//   N x W, N x K, N x N coupling matrix (weights), N x phases
// Fills cfg.adjacency, sets ALZ-free Kuramoto with Gamma = 0, legacy graph
// naming and transient handling.
bool read_legacy_graph_file(const std::string& path, SimConfig& cfg,
                            std::string* error = nullptr);

}  // namespace nco
