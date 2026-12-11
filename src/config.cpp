#include "nco/config.hpp"

#include <algorithm>
#include <cctype>

namespace nco {
namespace {

std::string lower(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return text;
}

}  // namespace

std::string to_string(Model model) {
    switch (model) {
        case Model::ALZ:
            return "alz";
        case Model::SakaguchiKuramoto:
            return "sakaguchi-kuramoto";
        case Model::Winfree:
            return "winfree";
        case Model::ThetaNeuron:
            return "theta-neuron";
        case Model::StuartLandau:
            return "stuart-landau";
        case Model::FitzHughNagumo:
            return "fitzhugh-nagumo";
        case Model::VanDerPol:
            return "van-der-pol";
        case Model::Rossler:
            return "rossler";
        case Model::Lorenz:
            return "lorenz";
        case Model::Kuramoto:
        default:
            return "kuramoto";
    }
}

std::string to_string(Activity activity) {
    switch (activity) {
        case Activity::Sin:
            return "sin";
        case Activity::Cos:
            return "cos";
        case Activity::Real:
            return "real";
        case Activity::Imag:
            return "imag";
        case Activity::Amplitude:
            return "amplitude";
        case Activity::V:
            return "v";
        case Activity::Recovery:
            return "w";
        case Activity::X:
            return "x";
        case Activity::Y:
            return "y";
        case Activity::Z:
            return "z";
        case Activity::Phase:
        default:
            return "phase";
    }
}

std::string to_string(ControlMode mode) {
    switch (mode) {
        case ControlMode::Influential:
            return "influential";
        case ControlMode::AbsorbantControls:
            return "absorbant-controls";
        case ControlMode::AbsorbantOthers:
            return "absorbant-others";
        case ControlMode::None:
        default:
            return "none";
    }
}

bool parse_bool(const std::string& text, bool& out) {
    const std::string v = lower(text);
    if (v == "true" || v == "1") {
        out = true;
        return true;
    }
    if (v == "false" || v == "0") {
        out = false;
        return true;
    }
    return false;
}

bool parse_tristate(const std::string& text, TriState& out) {
    const std::string v = lower(text);
    if (v == "true") {
        out = TriState::True;
        return true;
    }
    if (v == "false") {
        out = TriState::False;
        return true;
    }
    if (v == "only") {
        out = TriState::Only;
        return true;
    }
    return false;
}

bool parse_activity(const std::string& text, Activity& out) {
    const std::string v = lower(text);
    if (v == "phase") {
        out = Activity::Phase;
        return true;
    }
    if (v == "sin") {
        out = Activity::Sin;
        return true;
    }
    if (v == "cos") {
        out = Activity::Cos;
        return true;
    }
    if (v == "real" || v == "re") {
        out = Activity::Real;
        return true;
    }
    if (v == "imag" || v == "im") {
        out = Activity::Imag;
        return true;
    }
    if (v == "amplitude" || v == "amp" || v == "abs") {
        out = Activity::Amplitude;
        return true;
    }
    if (v == "v" || v == "voltage") {
        out = Activity::V;
        return true;
    }
    if (v == "w" || v == "recovery") {
        out = Activity::Recovery;
        return true;
    }
    if (v == "x") {
        out = Activity::X;
        return true;
    }
    if (v == "y") {
        out = Activity::Y;
        return true;
    }
    if (v == "z") {
        out = Activity::Z;
        return true;
    }
    return false;
}

bool parse_model(const std::string& text, Model& out) {
    const std::string v = lower(text);
    if (v == "kuramoto" || v == "ck" || v == "adler-kuramoto") {
        out = Model::Kuramoto;
        return true;
    }
    if (v == "alz" || v == "adler-alonso" || v == "alonso") {
        out = Model::ALZ;
        return true;
    }
    if (v == "sakaguchi-kuramoto" || v == "sakaguchi" || v == "sk") {
        out = Model::SakaguchiKuramoto;
        return true;
    }
    if (v == "winfree") {
        out = Model::Winfree;
        return true;
    }
    if (v == "theta-neuron" || v == "theta" || v == "qif") {
        out = Model::ThetaNeuron;
        return true;
    }
    if (v == "stuart-landau" || v == "stuart_landau" || v == "sl") {
        out = Model::StuartLandau;
        return true;
    }
    if (v == "fitzhugh-nagumo" || v == "fitzhugh_nagumo" || v == "fhn") {
        out = Model::FitzHughNagumo;
        return true;
    }
    if (v == "van-der-pol" || v == "van_der_pol" || v == "vdp") {
        out = Model::VanDerPol;
        return true;
    }
    if (v == "rossler") {
        out = Model::Rossler;
        return true;
    }
    if (v == "lorenz") {
        out = Model::Lorenz;
        return true;
    }
    return false;
}

bool parse_control_mode(const std::string& text, ControlMode& out) {
    const std::string v = lower(text);
    if (v == "none" || v == "off" || v == "false") {
        out = ControlMode::None;
        return true;
    }
    if (v == "influential") {
        out = ControlMode::Influential;
        return true;
    }
    if (v == "absorbant-controls" || v == "absorbant_controls" ||
        v == "absorbantcontrols") {
        out = ControlMode::AbsorbantControls;
        return true;
    }
    if (v == "absorbant-others" || v == "absorbant_others" ||
        v == "absorbantothers") {
        out = ControlMode::AbsorbantOthers;
        return true;
    }
    return false;
}

std::string to_string(GraphGenerator generator) {
    switch (generator) {
        case GraphGenerator::ErdosRenyi:
            return "erdos-renyi";
        case GraphGenerator::WattsStrogatz:
            return "watts-strogatz";
        case GraphGenerator::BarabasiAlbert:
            return "barabasi-albert";
        case GraphGenerator::RingRewire:
            return "ring-rewire";
        case GraphGenerator::None:
        default:
            return "none";
    }
}

}  // namespace nco
