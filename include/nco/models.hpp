#pragma once

#include "nco/config.hpp"

#include <string>
#include <vector>

namespace nco {

// Number of real state variables per oscillator.
int state_dimension(Model model);

// True for the scalar phase-oscillator models.
bool is_phase_model(Model model);

// True for models whose trajectories are expected to be chaotic.
bool is_chaotic(Model model);

// Legacy Kuramoto/ALZ alternate the sign of K with node index; new models do not.
bool uses_alternating_k(Model model);

// Default output observable name for a model.
std::string default_observable_name(Model model);

// Model-aware observable validation.
bool validate_observable(Model model, Activity activity);

// Validate cross-flag/model constraints. Returns false and fills `error`.
bool validate_model_config(const SimConfig& cfg, std::string* error);

// Generate seeded random initial state (N * state_dimension doubles).
void random_model_state(const SimConfig& cfg, std::vector<double>& out);

// Evaluate the full coupled RHS. `y` and `f` have N * state_dimension entries.
void model_rhs(const SimConfig& cfg,
               const std::vector<std::vector<Neighbor>>& neighbors,
               const std::vector<char>& isControl,
               const double* y,
               double* f);

// Extract the selected observable from one node's state block.
double model_observable(const double* node_state, const SimConfig& cfg);

// Generic observable-based perturbation for non-legacy models.
void perturb_model_state(const SimConfig& cfg, std::vector<double>& state);

// Model-specific filename parameter suffix (starts with '_' values, no leading
// separator unless needed). Empty for legacy models.
std::string model_filename_parameters(const SimConfig& cfg);

}  // namespace nco
