#include "io/parameters/ParamOptions.hpp"

#include "utils/FileUtils.hpp"
#include "utils/common.hpp"

#include <string>

namespace knotergy {

void ParamOptions::set_energy_model(const std::string& name) {
    if (name == "VR") {
        pk_free_energy_model = PKFreeEnergyModel::ViennaRNA2;
    } else if (name == "RS") {
        pk_free_energy_model = PKFreeEnergyModel::efn2;
    } else {
        THROW_ERROR("Unknown energy model: " + name);
    }
    pk_free_energy_model_explicitly_set = true;
}

void ParamOptions::check() const {
    if (!pk_free_param_path.empty() && !FileUtils::file_exists(pk_free_param_path)) {
        THROW_ERROR("Parameter file not found: " + pk_free_param_path);
    }

    for (const std::string& mod_path : mod_param_paths) {
        if (!FileUtils::file_exists(mod_path)) {
            THROW_ERROR("Modified bases parameter path not found: " + mod_path);
        }
    }

    if (dangle < 0 || dangle > 4) {
        THROW_ERROR("Invalid dangle value: " + std::to_string(dangle) +
                    ". Dangle must be between 0 and 4.");
    }

    if (round_value < 0 || round_value > 5) {
        THROW_ERROR("Invalid round value: " + std::to_string(round_value) +
                    ". Round must be between 0 and 5.");
    }
}

}  // namespace knotergy
