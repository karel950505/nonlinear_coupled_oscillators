#include "nco/filenames.hpp"

#include "nco/models.hpp"

#include <string>

namespace nco {
namespace {

std::string normalize_directory(const std::string& path) {
    if (path.empty()) {
        return "./";
    }
    const char last = path.back();
    if (last != '/' && last != '\\') {
        return path + '/';
    }
    return path;
}

}  // namespace

std::string format_double(double value) {
    // std::to_string(double) is exactly what the original wrappers used, so
    // filenames keep the same six-decimal representation (e.g. 2.000000).
    return std::to_string(value);
}

std::string activity_name(Activity activity) {
    return to_string(activity);
}

std::string modern_filename(const SimConfig& cfg,
                            bool pert,
                            bool transposed,
                            bool withControlSuffix) {
    std::string name = normalize_directory(cfg.path);
    if (pert) {
        name += "pert_";
    }
    if (cfg.binarize) {
        name += "binarized_";
    }
    name += "activity_";
    name += activity_name(cfg.activity);
    name += "_W=" + format_double(cfg.W);
    name += "_Gamma=" + format_double(cfg.Gamma);
    name += "_K=" + format_double(cfg.K);
    name += "_N=" + std::to_string(cfg.N);
    name += "_T=" + std::to_string(cfg.T);
    name += "_deltaT=" + format_double(cfg.deltaT);
    name += "_range=" + std::to_string(cfg.range);
    if (withControlSuffix) {
        name += "_IndependentControlUnits=" + std::to_string(cfg.controlUnitsCount);
    }
    name += ".dat";

    if (transposed) {
        // createFileName* prepends its prefix after the final path separator
        // (or at the very start when the path has none).
        const std::size_t pos = name.find_last_of("/\\");
        name.insert(pos == std::string::npos ? 0 : pos + 1, "transposed_");
    }
    return name;
}

std::string graph_filename(const SimConfig& cfg, bool pert, bool transposed) {
    std::string name = normalize_directory(cfg.path);
    if (pert) {
        name += "pert_";
    }
    if (transposed) {
        name += "transposed_";
    }
    if (cfg.binarize) {
        name += "binarized_";
    }
    name += "activity_";
    name += activity_name(cfg.activity);
    name += "_W=" + format_double(cfg.W);
    name += "_Gamma=" + format_double(cfg.Gamma);
    name += "_K=" + format_double(cfg.K);
    name += "_N=" + std::to_string(cfg.N);
    name += "_T=" + std::to_string(cfg.T);
    name += "_deltaT=" + format_double(cfg.deltaT);
    name += "_range=" + std::to_string(cfg.range);
    name += ".dat";
    return name;
}

std::string model_filename(const SimConfig& cfg,
                           bool pert,
                           bool transposed,
                           bool withControlSuffix) {
    std::string name = normalize_directory(cfg.path);
    if (transposed) {
        name += "transposed_";
    }
    if (pert) {
        name += "pert_";
    }
    if (cfg.binarize) {
        name += "binarized_";
    }
    name += activity_name(cfg.activity);
    name += "_model=" + to_string(cfg.model);
    name += "_N=" + std::to_string(cfg.N);
    name += "_T=" + std::to_string(cfg.T);
    name += "_deltaT=" + format_double(cfg.deltaT);
    name += "_range=" + std::to_string(cfg.range);
    name += model_filename_parameters(cfg);
    if (withControlSuffix) {
        name += "_IndependentControlUnits=" + std::to_string(cfg.controlUnitsCount);
    }
    name += ".dat";
    return name;
}

std::string legacy_filename(const SimConfig& cfg, const std::string& kind) {
    return normalize_directory(cfg.path) + kind + cfg.legacyInputName;
}

}  // namespace nco
