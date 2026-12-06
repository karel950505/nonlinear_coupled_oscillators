#pragma once

#include "nco/config.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace nco {

// Seed the C rand() generator once per run. seed == 0 uses the clock.
void seed_rng(std::uint64_t seed);

// Legacy uniform phases in [0, 2*pi).
void random_phases(int N, std::vector<double>& out);

// Legacy non-repeating control-unit indices.
void random_control_units(int N, int n, std::vector<int>& out);

// Read exactly N * stateDim doubles. Returns false and prints an error on
// failure. The state layout is node-major.
bool read_initial_conditions(const std::string& path, int N,
                             std::vector<double>& out, int stateDim = 1);

// Read up to n indices from `path`, then fill the remainder with random unique
// indices (legacy ReadControlUnits behaviour). Returns false on I/O failure.
bool read_control_units(const std::string& path, int N, int n, std::vector<int>& out);

void write_starting(const std::vector<double>& starting,
                    const std::string& path = "starting.txt");
void write_control_units(const std::vector<int>& units,
                         const std::string& path = "control_units.txt");

// Reproduce the legacy BitFlipper perturbation at `position`.
void bit_flip(int position, Activity activity, std::vector<double>& starting);

}  // namespace nco
