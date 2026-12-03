#pragma once

#include "nco/config.hpp"

namespace nco {

// Validate, prepare topology / parameters / initial conditions, integrate and
// write all requested outputs. Returns 0 on success, non-zero on failure.
int run(SimConfig cfg);

}  // namespace nco
