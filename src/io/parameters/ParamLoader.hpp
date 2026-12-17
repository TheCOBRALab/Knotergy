#pragma once

#include "io/input/CLIArgs.hpp"
#include "io/parameters/ModParams.hpp"
#include "io/parameters/PseudoknotParams.hpp"
#include "io/parameters/RNAstructureParams.hpp"
#include "io/parameters/ViennaParams.hpp"

namespace knotergy {

class ParamLoader {
   public:
    [[nodiscard]] static vrna_md_param load_vienna_params(const CLIArgs& args);
    [[nodiscard]] static rnastructure_param load_rnastructure_params(const CLIArgs& args);
    [[nodiscard]] static pk_param load_pseudoknot_params(const CLIArgs& args);
    [[nodiscard]] static all_mod_params load_modified_params(const CLIArgs& args);
    [[nodiscard]] static AllParams load_all_params(const CLIArgs& args);
};

}  // namespace knotergy
