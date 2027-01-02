#pragma once

#include "io/parameters/AllParams.hpp"
#include "io/parameters/PseudoknotParams.hpp"

#include <string>
#include <vector>

namespace knotergy {

/**
 * @brief Which parameters ParamLoader loads.
 *
 * The defaults are those of the command line without any option. A program that uses Knotergy sets
 * what it needs:
 *
 * @code
 *   knotergy::ParamOptions options;
 *   options.temperature = 25;
 *   options.set_energy_model("RS");
 *   const knotergy::AllParams params = knotergy::ParamLoader::load_all_params(options);
 * @endcode
 */
struct ParamOptions {
    // Parameter files.
    std::string pk_free_param_path;
    std::string pseudo_param_path = default_pk_param_path();
    std::vector<std::string> mod_param_paths;
    bool load_default_mod_params = false;  // True when -m is given with no path.
    bool disable_cache = false;

    // Energy model.
    double temperature = 37.0;  // Celsius.
    double salt = 1.021;        // M
    int dangle = 2;
    int round_value = 0;  // 0 means no rounding; see RoundMethod.
    PKFreeEnergyModel pk_free_energy_model = PKFreeEnergyModel::ViennaRNA2;
    PKEnergyModel pk_energy_model = PKEnergyModel::DP09;
    bool pk_free_energy_model_explicitly_set = false;
    bool pk_energy_model_explicitly_set = false;

    // Selects the pseudoknot-free model by its name on the command line, "VR" or "RS". Throws if
    // there is no such model.
    void set_energy_model(const std::string& name);

    // Throws when a file does not exist or a number is out of range. ParamLoader calls it.
    void check() const;

    RoundMethod round_method() const { return static_cast<RoundMethod>(round_value); }
};

}  // namespace knotergy
