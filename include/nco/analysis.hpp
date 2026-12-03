#pragma once

namespace nco {

int comparative(double value, double pattern, double error = 1e-6);
double order_parameter(const double* values, int N);
double mean_phase(const double* values, int N);

}  // namespace nco
