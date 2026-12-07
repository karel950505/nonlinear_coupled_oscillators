#include "nco/analysis.hpp"

#include <cmath>

namespace nco {
namespace {

#ifndef M_PI
constexpr double kPi = 3.14159265358979323846;
#else
constexpr double kPi = M_PI;
#endif

}  // namespace

int comparative(double value, double pattern, double error) {
    if (std::fabs(value - pattern) < error) {
        return 0;
    }
    return value > pattern ? 1 : -1;
}

double order_parameter(const double* values, int N) {
    if (N <= 0 || values == nullptr) {
        return 0.0;
    }
    double sum_sin = 0.0;
    double sum_cos = 0.0;
    for (int i = 0; i < N; ++i) {
        sum_cos += std::cos(values[i]);
        sum_sin += std::sin(values[i]);
    }
    return std::sqrt(sum_cos * sum_cos + sum_sin * sum_sin) /
           static_cast<double>(N);
}

double mean_phase(const double* values, int N) {
    if (N <= 0 || values == nullptr) {
        return 0.0;
    }
    double sum_sin = 0.0;
    double sum_cos = 0.0;
    for (int i = 0; i < N; ++i) {
        sum_cos += std::cos(values[i]);
        sum_sin += std::sin(values[i]);
    }
    if (sum_cos == 0.0 && sum_sin == 0.0) {
        return 0.0;
    }
    double angle = std::atan2(sum_sin, sum_cos);
    if (angle < 0.0) {
        angle += 2.0 * kPi;
    }
    return angle;
}

}  // namespace nco
