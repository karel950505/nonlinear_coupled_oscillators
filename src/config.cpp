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
    return model == Model::ALZ ? "alz" : "kuramoto";
}

std::string to_string(Activity activity) {
    switch (activity) {
        case Activity::Sin:
            return "sin";
        case Activity::Cos:
            return "cos";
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

}  // namespace nco
