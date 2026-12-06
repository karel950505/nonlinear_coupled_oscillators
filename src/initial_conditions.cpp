#include "nco/initial_conditions.hpp"

#include "nco/analysis.hpp"

#include <cmath>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iostream>
#include <set>

namespace nco {
namespace {

#ifndef M_PI
constexpr double kPi = 3.14159265358979323846;
#else
constexpr double kPi = M_PI;
#endif

// C math defines M_2_PI as 2/pi (not 2*pi). The legacy BitFlipper used it as
// the "high" phase for the phase activity, so preserve that exact value.
const double kM2Pi = 2.0 / kPi;

double clamp_acos(double value) {
    if (value > 1.0) {
        return 1.0;
    }
    if (value < -1.0) {
        return -1.0;
    }
    return value;
}

double clamp_asin(double value) {
    if (value > 1.0) {
        return 1.0;
    }
    if (value < -1.0) {
        return -1.0;
    }
    return value;
}

}  // namespace

void seed_rng(std::uint64_t seed) {
    std::srand(seed == 0 ? static_cast<unsigned>(std::time(nullptr))
                         : static_cast<unsigned>(seed));
}

void random_phases(int N, std::vector<double>& out) {
    out.resize(static_cast<std::size_t>(N));
    for (int i = 0; i < N; ++i) {
        out[static_cast<std::size_t>(i)] =
            static_cast<double>(std::rand() % 1000000000) / 1000000000.0 *
            2.0 * kPi;
    }
}

void random_control_units(int N, int n, std::vector<int>& out) {
    out.assign(static_cast<std::size_t>(n), 0);
    std::vector<int> available(static_cast<std::size_t>(N));
    for (int i = 0; i < N; ++i) {
        available[static_cast<std::size_t>(i)] = i;
    }
    int pool = N;
    for (int i = 0; i < n; ++i) {
        const int index = std::rand() % pool;
        out[static_cast<std::size_t>(i)] = available[static_cast<std::size_t>(index)];
        available[static_cast<std::size_t>(index)] =
            available[static_cast<std::size_t>(pool - 1)];
        --pool;
    }
}

bool read_initial_conditions(const std::string& path, int N,
                             std::vector<double>& out, int stateDim) {
    std::ifstream input(path);
    if (!input) {
        std::cerr << "Error: cannot open initial conditions file: " << path << "\n";
        return false;
    }
    const std::size_t count =
        static_cast<std::size_t>(N) * static_cast<std::size_t>(stateDim);
    out.assign(count, 0.0);
    for (std::size_t i = 0; i < count; ++i) {
        if (!(input >> out[i])) {
            std::cerr << "Error: initial conditions file has too few values: "
                      << path << "\n";
            return false;
        }
    }
    return true;
}

bool read_control_units(const std::string& path, int N, int n,
                        std::vector<int>& out) {
    std::ifstream input(path);
    if (!input) {
        std::cerr << "Error: cannot open control units file: " << path << "\n";
        return false;
    }

    out.clear();
    out.reserve(static_cast<std::size_t>(n));
    int value = 0;
    while (static_cast<int>(out.size()) < n && input >> value) {
        out.push_back(value);
    }

    std::set<int> unique(out.begin(), out.end());
    while (static_cast<int>(out.size()) < n) {
        const int candidate = std::rand() % N;
        if (unique.insert(candidate).second) {
            out.push_back(candidate);
        }
    }
    return true;
}

void write_starting(const std::vector<double>& starting, const std::string& path) {
    std::ofstream output(path);
    for (double phase : starting) {
        output << phase << "\n";
    }
}

void write_control_units(const std::vector<int>& units, const std::string& path) {
    std::ofstream output(path);
    for (int unit : units) {
        output << unit << "\n";
    }
}

void bit_flip(int position, Activity activity, std::vector<double>& starting) {
    const int N = static_cast<int>(starting.size());
    if (position < 0 || position >= N) {
        return;
    }
    // The legacy BitFlipper accumulated into an int and divided two ints, so
    // preserve that (lossy) arithmetic exactly.
    int sum = 0;
    if (activity == Activity::Cos) {
        for (double phase : starting) {
            sum += std::cos(phase);
        }
    } else if (activity == Activity::Sin) {
        for (double phase : starting) {
            sum += std::sin(phase);
        }
    } else {
        for (double phase : starting) {
            sum += phase;
        }
    }
    const double mean = sum / N;

    if (activity == Activity::Cos) {
        const double value = std::cos(starting[static_cast<std::size_t>(position)]);
        const bool high = comparative(value, mean) >= 0;
        starting[static_cast<std::size_t>(position)] =
            high ? std::acos(clamp_acos(0.0)) : std::acos(clamp_acos(1.0));
    } else if (activity == Activity::Sin) {
        const double value = std::sin(starting[static_cast<std::size_t>(position)]);
        const bool high = comparative(value, mean) >= 0;
        starting[static_cast<std::size_t>(position)] =
            high ? std::asin(clamp_asin(0.0)) : std::asin(clamp_asin(1.0));
    } else {
        const double value = starting[static_cast<std::size_t>(position)];
        const bool high = comparative(value, mean) >= 0;
        starting[static_cast<std::size_t>(position)] = high ? 0.0 : kM2Pi;
    }
}

}  // namespace nco
