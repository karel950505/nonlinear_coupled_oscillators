#include "nco/models.hpp"

#include "nco/filenames.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

namespace nco {
namespace {

#ifndef M_PI
constexpr double kPi = 3.14159265358979323846;
#else
constexpr double kPi = M_PI;
#endif

bool is_control(const SimConfig& cfg, const std::vector<char>& isControl,
                int index) {
    if (index < 0 || index >= cfg.N) {
        return false;
    }
    return isControl[static_cast<std::size_t>(index)] != 0;
}

bool neighbor_allowed(const SimConfig& cfg, const std::vector<char>& isControl,
                      int k, const Neighbor& neighbor) {
    switch (cfg.controlMode) {
        case ControlMode::None:
            return true;
        case ControlMode::Influential:
            return !is_control(cfg, isControl, k);
        case ControlMode::AbsorbantControls:
            return is_control(cfg, isControl, neighbor.controlIndex);
        case ControlMode::AbsorbantOthers:
            return !is_control(cfg, isControl, neighbor.controlIndex);
    }
    return true;
}

double uniform(double low, double high) {
    const double unit =
        static_cast<double>(std::rand() % 1000000000) / 1000000000.0;
    return low + (high - low) * unit;
}

double theta_pulse_normalization(double power) {
    const int n = static_cast<int>(std::lround(power));
    double numerator = std::pow(2.0, n);
    double factN = 1.0;
    double fact2N = 1.0;
    for (int i = 1; i <= n; ++i) {
        factN *= static_cast<double>(i);
    }
    for (int i = 1; i <= 2 * n; ++i) {
        fact2N *= static_cast<double>(i);
    }
    return numerator * factN * factN / fact2N;
}

int observable_component(Activity activity) {
    switch (activity) {
        case Activity::Imag:
        case Activity::Y:
            return 1;
        case Activity::Z:
            return 2;
        case Activity::V:
        case Activity::Recovery:
        case Activity::Real:
        case Activity::X:
        case Activity::Amplitude:
        case Activity::Phase:
        case Activity::Sin:
        case Activity::Cos:
        default:
            return 0;
    }
}

}  // namespace

int state_dimension(Model model) {
    switch (model) {
        case Model::StuartLandau:
        case Model::FitzHughNagumo:
        case Model::VanDerPol:
            return 2;
        case Model::Rossler:
        case Model::Lorenz:
            return 3;
        default:
            return 1;
    }
}

bool is_phase_model(Model model) {
    return model == Model::Kuramoto || model == Model::ALZ ||
           model == Model::SakaguchiKuramoto || model == Model::Winfree ||
           model == Model::ThetaNeuron;
}

bool is_chaotic(Model model) {
    return model == Model::Rossler || model == Model::Lorenz;
}

bool uses_alternating_k(Model model) {
    return model == Model::Kuramoto || model == Model::ALZ;
}

std::string default_observable_name(Model model) {
    switch (model) {
        case Model::StuartLandau:
            return "amplitude";
        case Model::FitzHughNagumo:
            return "v";
        case Model::VanDerPol:
        case Model::Rossler:
        case Model::Lorenz:
            return "x";
        default:
            return "phase";
    }
}

bool validate_observable(Model model, Activity activity) {
    switch (model) {
        case Model::Kuramoto:
        case Model::ALZ:
        case Model::SakaguchiKuramoto:
        case Model::Winfree:
        case Model::ThetaNeuron:
            return activity == Activity::Phase || activity == Activity::Sin ||
                   activity == Activity::Cos;
        case Model::StuartLandau:
            return activity == Activity::Phase || activity == Activity::Sin ||
                   activity == Activity::Cos || activity == Activity::Real ||
                   activity == Activity::Imag ||
                   activity == Activity::Amplitude;
        case Model::FitzHughNagumo:
            return activity == Activity::V || activity == Activity::Recovery;
        case Model::VanDerPol:
            return activity == Activity::X || activity == Activity::Y;
        case Model::Rossler:
        case Model::Lorenz:
            return activity == Activity::X || activity == Activity::Y ||
                   activity == Activity::Z;
    }
    return false;
}

bool validate_model_config(const SimConfig& cfg, std::string* error) {
    auto fail = [error](const std::string& message) {
        if (error != nullptr) {
            *error = message;
        }
        return false;
    };

    if (!validate_observable(cfg.model, cfg.activity)) {
        return fail("observable '" + to_string(cfg.activity) +
                    "' is not valid for model '" + to_string(cfg.model) + "'");
    }

    const bool uses_gamma = cfg.model == Model::Kuramoto ||
                            cfg.model == Model::ALZ ||
                            cfg.model == Model::SakaguchiKuramoto;
    if (!uses_gamma && cfg.Gamma != 0.0) {
        return fail("Gamma is only used by Kuramoto, ALZ, and "
                    "Sakaguchi-Kuramoto models");
    }

    if (cfg.model == Model::ThetaNeuron) {
        const double power = cfg.modelParams.thetaPulsePower;
        if (power < 1.0 || power > 20.0 ||
            std::fabs(power - std::round(power)) > 1e-9) {
            return fail("theta pulse power must be an integer between 1 and 20");
        }
    }
    if (cfg.model == Model::FitzHughNagumo &&
        cfg.modelParams.fhnEpsilon <= 0.0) {
        return fail("FitzHugh-Nagumo epsilon must be positive");
    }
    if (cfg.model == Model::StuartLandau &&
        cfg.modelParams.stuartLandauMu < 0.0) {
        return fail("Stuart-Landau mu must be non-negative");
    }

    return true;
}

void random_model_state(const SimConfig& cfg, std::vector<double>& out) {
    const int dim = state_dimension(cfg.model);
    out.assign(static_cast<std::size_t>(cfg.N) * static_cast<std::size_t>(dim),
               0.0);
    for (int k = 0; k < cfg.N; ++k) {
        double* state = &out[static_cast<std::size_t>(k) *
                             static_cast<std::size_t>(dim)];
        switch (cfg.model) {
            case Model::StuartLandau:
                state[0] = uniform(-1.0, 1.0);
                state[1] = uniform(-1.0, 1.0);
                break;
            case Model::FitzHughNagumo:
                state[0] = uniform(-2.0, 2.0);
                state[1] = uniform(-1.0, 1.0);
                break;
            case Model::VanDerPol:
                state[0] = uniform(-2.0, 2.0);
                state[1] = uniform(-2.0, 2.0);
                break;
            case Model::Rossler:
                state[0] = uniform(-1.0, 1.0);
                state[1] = uniform(-1.0, 1.0);
                state[2] = uniform(0.0, 2.0);
                break;
            case Model::Lorenz:
                state[0] = uniform(-1.0, 1.0);
                state[1] = uniform(-1.0, 1.0);
                state[2] = uniform(-1.0, 1.0);
                break;
            default:
                state[0] = uniform(0.0, 2.0 * kPi);
                break;
        }
    }
}

void model_rhs(const SimConfig& cfg,
               const std::vector<std::vector<Neighbor>>& neighbors,
               const std::vector<char>& isControl,
               const double* y,
               double* f) {
    const int dim = state_dimension(cfg.model);
    const ModelParameters& p = cfg.modelParams;
    const double pulsePower = p.thetaPulsePower;
    const double pulseNorm = theta_pulse_normalization(pulsePower);

    for (int k = 0; k < cfg.N; ++k) {
        const double* yk =
            y + static_cast<std::size_t>(k) * static_cast<std::size_t>(dim);
        double* fk =
            f + static_cast<std::size_t>(k) * static_cast<std::size_t>(dim);

        switch (cfg.model) {
            case Model::Kuramoto:
            case Model::ALZ:
            case Model::SakaguchiKuramoto: {
                double sum = 0.0;
                for (const Neighbor& neighbor :
                     neighbors[static_cast<std::size_t>(k)]) {
                    if (!neighbor_allowed(cfg, isControl, k, neighbor)) {
                        continue;
                    }
                    const double other =
                        y[static_cast<std::size_t>(neighbor.index) *
                          static_cast<std::size_t>(dim)];
                    if (cfg.model == Model::Kuramoto) {
                        sum += neighbor.weight * std::sin(other - yk[0]);
                    } else if (cfg.model == Model::ALZ) {
                        sum += neighbor.weight * std::cos(other);
                    } else {
                        sum += neighbor.weight *
                               std::sin(other - yk[0] - p.phaseLag);
                    }
                }
                fk[0] = cfg.Wk[static_cast<std::size_t>(k)] +
                        cfg.Gammak[static_cast<std::size_t>(k)] *
                            std::cos(yk[0]) +
                        cfg.Kk[static_cast<std::size_t>(k)] * sum;
                break;
            }
            case Model::Winfree: {
                double sum = 0.0;
                for (const Neighbor& neighbor :
                     neighbors[static_cast<std::size_t>(k)]) {
                    if (!neighbor_allowed(cfg, isControl, k, neighbor)) {
                        continue;
                    }
                    const double other =
                        y[static_cast<std::size_t>(neighbor.index) *
                          static_cast<std::size_t>(dim)];
                    sum += neighbor.weight * (1.0 + std::cos(other));
                }
                fk[0] = cfg.Wk[static_cast<std::size_t>(k)] +
                        (cfg.Kk[static_cast<std::size_t>(k)] /
                         static_cast<double>(cfg.N)) *
                            sum * (-std::sin(yk[0]));
                break;
            }
            case Model::ThetaNeuron: {
                double sum = 0.0;
                for (const Neighbor& neighbor :
                     neighbors[static_cast<std::size_t>(k)]) {
                    if (!neighbor_allowed(cfg, isControl, k, neighbor)) {
                        continue;
                    }
                    const double other =
                        y[static_cast<std::size_t>(neighbor.index) *
                          static_cast<std::size_t>(dim)];
                    sum += neighbor.weight * pulseNorm *
                           std::pow(1.0 - std::cos(other), pulsePower);
                }
                const double eta = cfg.Wk[static_cast<std::size_t>(k)];
                fk[0] = 1.0 - std::cos(yk[0]) +
                        (1.0 + std::cos(yk[0])) *
                            (eta + cfg.Kk[static_cast<std::size_t>(k)] * sum);
                break;
            }
            case Model::StuartLandau: {
                double sumReal = 0.0;
                double sumImag = 0.0;
                for (const Neighbor& neighbor :
                     neighbors[static_cast<std::size_t>(k)]) {
                    if (!neighbor_allowed(cfg, isControl, k, neighbor)) {
                        continue;
                    }
                    const double* other =
                        y + static_cast<std::size_t>(neighbor.index) *
                                static_cast<std::size_t>(dim);
                    sumReal += neighbor.weight * (other[0] - yk[0]);
                    sumImag += neighbor.weight * (other[1] - yk[1]);
                }
                const double x = yk[0];
                const double imag = yk[1];
                const double radius2 = x * x + imag * imag;
                const double coupling = cfg.Kk[static_cast<std::size_t>(k)];
                const double mu = p.stuartLandauMu;
                const double omega = cfg.Wk[static_cast<std::size_t>(k)];
                fk[0] = mu * x - omega * imag - radius2 * x + coupling * sumReal;
                fk[1] = omega * x + mu * imag - radius2 * imag +
                        coupling * sumImag;
                break;
            }
            case Model::FitzHughNagumo: {
                double sum = 0.0;
                for (const Neighbor& neighbor :
                     neighbors[static_cast<std::size_t>(k)]) {
                    if (!neighbor_allowed(cfg, isControl, k, neighbor)) {
                        continue;
                    }
                    const double other =
                        y[static_cast<std::size_t>(neighbor.index) *
                          static_cast<std::size_t>(dim)];
                    sum += neighbor.weight * (other - yk[0]);
                }
                const double v = yk[0];
                const double recovery = yk[1];
                fk[0] = v - (v * v * v) / 3.0 - recovery + p.fhnCurrent +
                        cfg.Kk[static_cast<std::size_t>(k)] * sum;
                fk[1] = p.fhnEpsilon * (v + p.fhnA - p.fhnB * recovery);
                break;
            }
            case Model::VanDerPol: {
                double sum = 0.0;
                for (const Neighbor& neighbor :
                     neighbors[static_cast<std::size_t>(k)]) {
                    if (!neighbor_allowed(cfg, isControl, k, neighbor)) {
                        continue;
                    }
                    const double other =
                        y[static_cast<std::size_t>(neighbor.index) *
                          static_cast<std::size_t>(dim)];
                    sum += neighbor.weight * (other - yk[0]);
                }
                const double x = yk[0];
                fk[0] = yk[1];
                fk[1] = p.vdpMu * (1.0 - x * x) * yk[1] - x +
                        cfg.Kk[static_cast<std::size_t>(k)] * sum;
                break;
            }
            case Model::Rossler: {
                double sum = 0.0;
                for (const Neighbor& neighbor :
                     neighbors[static_cast<std::size_t>(k)]) {
                    if (!neighbor_allowed(cfg, isControl, k, neighbor)) {
                        continue;
                    }
                    const double other =
                        y[static_cast<std::size_t>(neighbor.index) *
                          static_cast<std::size_t>(dim)];
                    sum += neighbor.weight * (other - yk[0]);
                }
                fk[0] = -yk[1] - yk[2] +
                        cfg.Kk[static_cast<std::size_t>(k)] * sum;
                fk[1] = yk[0] + p.rosslerA * yk[1];
                fk[2] = p.rosslerB + yk[2] * (yk[0] - p.rosslerC);
                break;
            }
            case Model::Lorenz: {
                double sum = 0.0;
                for (const Neighbor& neighbor :
                     neighbors[static_cast<std::size_t>(k)]) {
                    if (!neighbor_allowed(cfg, isControl, k, neighbor)) {
                        continue;
                    }
                    const double other =
                        y[static_cast<std::size_t>(neighbor.index) *
                          static_cast<std::size_t>(dim)];
                    sum += neighbor.weight * (other - yk[0]);
                }
                fk[0] = p.lorenzSigma * (yk[1] - yk[0]) +
                        cfg.Kk[static_cast<std::size_t>(k)] * sum;
                fk[1] = yk[0] * (p.lorenzRho - yk[2]) - yk[1];
                fk[2] = yk[0] * yk[1] - p.lorenzBeta * yk[2];
                break;
            }
        }
    }
}

double model_observable(const double* node_state, const SimConfig& cfg) {
    switch (cfg.model) {
        case Model::Kuramoto:
        case Model::ALZ:
        case Model::SakaguchiKuramoto:
        case Model::Winfree:
        case Model::ThetaNeuron:
            switch (cfg.activity) {
                case Activity::Sin:
                    return std::sin(node_state[0]);
                case Activity::Cos:
                    return std::cos(node_state[0]);
                case Activity::Phase:
                default:
                    return node_state[0];
            }
        case Model::StuartLandau: {
            const double x = node_state[0];
            const double y = node_state[1];
            switch (cfg.activity) {
                case Activity::Real:
                    return x;
                case Activity::Imag:
                    return y;
                case Activity::Amplitude:
                    return std::hypot(x, y);
                case Activity::Sin:
                    return std::sin(std::atan2(y, x));
                case Activity::Cos:
                    return std::cos(std::atan2(y, x));
                case Activity::Phase:
                default:
                    return std::atan2(y, x);
            }
        }
        case Model::FitzHughNagumo:
            return cfg.activity == Activity::Recovery ? node_state[1]
                                                       : node_state[0];
        case Model::VanDerPol:
            return cfg.activity == Activity::Y ? node_state[1] : node_state[0];
        case Model::Rossler:
        case Model::Lorenz:
            if (cfg.activity == Activity::Y) {
                return node_state[1];
            }
            if (cfg.activity == Activity::Z) {
                return node_state[2];
            }
            return node_state[0];
    }
    return 0.0;
}

void perturb_model_state(const SimConfig& cfg, std::vector<double>& state) {
    const int dim = state_dimension(cfg.model);
    const int position = cfg.N / 2;
    if (position < 0 || position >= cfg.N) {
        return;
    }

    std::vector<double> values(static_cast<std::size_t>(cfg.N), 0.0);
    double mean = 0.0;
    for (int k = 0; k < cfg.N; ++k) {
        values[static_cast<std::size_t>(k)] = model_observable(
            &state[static_cast<std::size_t>(k) *
                   static_cast<std::size_t>(dim)],
            cfg);
        mean += values[static_cast<std::size_t>(k)];
    }
    mean /= static_cast<double>(cfg.N);

    const double current = values[static_cast<std::size_t>(position)];
    const double minimum =
        *std::min_element(values.begin(), values.end());
    const double maximum =
        *std::max_element(values.begin(), values.end());
    const int component = observable_component(cfg.activity);
    state[static_cast<std::size_t>(position) * static_cast<std::size_t>(dim) +
          static_cast<std::size_t>(component)] =
        current >= mean ? minimum : maximum;
}

std::string model_filename_parameters(const SimConfig& cfg) {
    const ModelParameters& p = cfg.modelParams;
    auto field = [](const char* name, double value) {
        return std::string("_") + name + "=" + format_double(value);
    };

    switch (cfg.model) {
        case Model::SakaguchiKuramoto:
            return field("alpha", p.phaseLag);
        case Model::ThetaNeuron:
            return field("pulse", p.thetaPulsePower);
        case Model::StuartLandau:
            return field("mu", p.stuartLandauMu);
        case Model::FitzHughNagumo:
            return field("epsilon", p.fhnEpsilon) + field("a", p.fhnA) +
                   field("b", p.fhnB) + field("I", p.fhnCurrent);
        case Model::VanDerPol:
            return field("mu", p.vdpMu);
        case Model::Rossler:
            return field("a", p.rosslerA) + field("b", p.rosslerB) +
                   field("c", p.rosslerC);
        case Model::Lorenz:
            return field("sigma", p.lorenzSigma) + field("rho", p.lorenzRho) +
                   field("beta", p.lorenzBeta);
        case Model::Kuramoto:
        case Model::ALZ:
        case Model::Winfree:
        default:
            return "";
    }
}

}  // namespace nco
