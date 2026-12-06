#pragma once

#include "nco/cli.hpp"
#include "nco/config.hpp"

#include <string>
#include <vector>

namespace nco {
namespace wrappers {

// New-model wrappers are presets over the unified CLI: inject -M <model> and
// forward every remaining flag unchanged.
inline int run_model_cli(int argc, char** argv, Model model) {
    std::string modelName = to_string(model);
    std::vector<char*> args;
    args.reserve(static_cast<std::size_t>(argc) + 3);
    args.push_back(argv[0]);
    args.push_back(const_cast<char*>("-M"));
    args.push_back(const_cast<char*>(modelName.c_str()));
    for (int i = 1; i < argc; ++i) {
        args.push_back(argv[i]);
    }
    return run_unified_cli(static_cast<int>(args.size()), args.data());
}

}  // namespace wrappers
}  // namespace nco
