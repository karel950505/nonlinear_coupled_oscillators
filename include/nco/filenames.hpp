#pragma once

#include "nco/config.hpp"

#include <string>

namespace nco {

std::string format_double(double value);
std::string activity_name(Activity activity);

// Modern activity/transposed filename. `transposed` inserts the transposed_
// prefix using the createFileName/createFileNameII ordering (prefix before
// pert_). `withControlSuffix` appends _IndependentControlUnits=<n>.
std::string modern_filename(const SimConfig& cfg,
                            bool pert,
                            bool transposed,
                            bool withControlSuffix);

// Graph-solver naming order (pert_ before transposed_).
std::string graph_filename(const SimConfig& cfg, bool pert, bool transposed);

// New-model filename. Includes the model name, observable, and model-specific
// parameters so runs from different models cannot collide.
std::string model_filename(const SimConfig& cfg,
                           bool pert,
                           bool transposed,
                           bool withControlSuffix);

// Legacy input-based naming. `kind` is one of "binarized_activity_",
// "transposed_binarized_activity_" or "phase_".
std::string legacy_filename(const SimConfig& cfg, const std::string& kind);

}  // namespace nco
