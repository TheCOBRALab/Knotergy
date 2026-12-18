#pragma once

#include "io/input/CLIArgs.hpp"
#include "io/parameters/ModParams.hpp"
#include "io/parameters/PseudoknotParams.hpp"
#include "io/parameters/RNAstructureParams.hpp"
#include "io/parameters/ViennaParams.hpp"

namespace knotergy {

/**
 * @brief Loads the parameters that the command line names.
 *
 * -P and -m take paths to ViennaRNA's or RNAstructure's parameters. -P decides which, and -m has
 * to be of the same type:
 * - ViennaRNA: -P is a parameter file, -m a .json file or a folder of them.
 * - RNAstructure: -P is the folder of a set, as in params/RNAstructure, and -m is the folder of
 *   another set, whose modified base is added to it.
 *
 * -m without a path loads all the modified bases in params/ of that type. Without -P, -EM decides
 * the type, and its default parameters are loaded.
 */
class ParamLoader {
   public:
    [[nodiscard]] static vrna_md_param load_vienna_params(const CLIArgs& args);
    /// The modified bases are included: RNAstructure has them in the same tables.
    [[nodiscard]] static rnastructure_param load_rnastructure_params(const CLIArgs& args);
    [[nodiscard]] static pk_param load_pseudoknot_params(const CLIArgs& args);
    /// ViennaRNA's modified bases. See RNAstructureParams::modified_bases() for RNAstructure's.
    [[nodiscard]] static all_mod_params load_modified_params(const CLIArgs& args);
    /// Throws when -P, -m and -EM are not of the same type.
    [[nodiscard]] static AllParams load_all_params(const CLIArgs& args);
};

}  // namespace knotergy
