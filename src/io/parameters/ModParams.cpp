#include "ModParams.hpp"

#include "utils/FileUtils.hpp"

#include <algorithm>

namespace knotergy {

const modified_base_param* all_mod_params::get_modified_base_param(
    const std::string& modified_base) const {
    auto it = mod_param_lookup.find(modified_base);
    if (it != mod_param_lookup.end()) {
        return it->second;
    }
    return nullptr;
}

const std::string* all_mod_params::get_unmodified_base(const std::string& modified_base) const {
    auto it = mod_to_unmod_lookup.find(modified_base);
    if (it != mod_to_unmod_lookup.end()) {
        return it->second;
    }
    return nullptr;
}

void all_mod_params::build_lookup() {
    mod_param_lookup.reserve(mod_params_.size());
    mod_to_unmod_lookup.reserve(mod_params_.size());
    for (const modified_base_param& param : mod_params_) {
        mod_param_lookup[param.modified_base()] = &param;
        mod_to_unmod_lookup[param.modified_base()] = &param.fallback_base();
    }
}

// ---------------- Load Modified Base Parameters ----------------

namespace {
std::vector<modified_base_param>::iterator find_base(std::vector<modified_base_param>& params,
                                                     const std::string& base) {
    return std::find_if(params.begin(), params.end(), [&](const modified_base_param& param) {
        return param.modified_base() == base;
    });
}
}  // namespace

std::vector<modified_base_param> ModParams::load_modified_energy_parameters(
    const std::string& path) {
    if (path.empty()) {
        return {};
    }

    if (!FileUtils::file_exists(path)) {
        THROW_ERROR("Modified parameters JSON file \"" + path + "\" not found.");
    }

    const bool is_folder = FileUtils::is_directory(path);
    string_list all_files;
    if (FileUtils::is_file(path)) {
        all_files.push_back(path);
    } else if (is_folder) {
        all_files = FileUtils::get_files_in_dir(path);
    }

    std::vector<modified_base_param> params_list;

    for (const std::string& file : all_files) {
        // Only .json files have parameters. The size check keeps substr() from throwing on names
        // shorter than ".json".
        if (file.size() < 5 || file.substr(file.size() - 5) != ".json") continue;

        // Some bases have more than one file (two for Ψ, for example). The extra ones have
        // "default": false, so loading a folder skips them. A file without "default" counts as
        // true. A file that the user names is always loaded.
        const json data = read_json(file);
        if (is_folder && !data.at("modified_base").value("default", true)) continue;

        // Two default files for the same base: files in a folder have no fixed order, so the one
        // that is used would be random. Stop and let the user choose.
        modified_base_param param = parse_modified_base(data, file);
        if (find_base(params_list, param.modified_base()) != params_list.end()) {
            THROW_ERROR("The folder \"" + path + "\" has two files for the modified base '" +
                        param.modified_base() + "'. Name the files to use, one -m for each.");
        }
        params_list.push_back(std::move(param));
    }

    if (params_list.empty()) {
        THROW_ERROR("No modified base parameters (.json) in \"" + path +
                    "\". (RNAstructure's sets can only be added to an RNAstructure set.)");
    }

    return params_list;
}

json ModParams::read_json(const std::string& file) {
    std::ifstream f = FileUtils::open_input(file);
    if (!f.is_open()) {
        THROW_ERROR("Unable to open modified base parameter file: " + file);
    }
    return json::parse(f);
}

modified_base_param ModParams::parse_modified_base_json(const std::string& jsonFile) {
    return parse_modified_base(read_json(jsonFile), jsonFile);
}

modified_base_param ModParams::parse_modified_base(const json& data, const std::string& jsonFile) {
    const json& mod = data.at("modified_base");

    warn_if_missing(mod, "name", jsonFile);
    warn_if_missing(mod, "unmodified", jsonFile);
    warn_if_missing(mod, "one_letter_code", jsonFile);
    warn_if_missing(mod, "fallback", jsonFile);
    warn_if_missing(mod, "pairing_partners", jsonFile);

    modified_base_param params(
        mod.value("name", ""), mod.value("unmodified", ""), mod.value("one_letter_code", ""),
        mod.value("fallback", ""), mod.value("pairing_partners", string_list{}),
        mod.value("stacking_energies", param_map{}), mod.value("stacking_enthalpies", param_map{}),
        mod.value("terminal_energies", param_map{}), mod.value("terminal_enthalpies", param_map{}),
        mod.value("mismatch_energies", param_map{}), mod.value("mismatch_enthalpies", param_map{}),
        mod.value("dangle5_energies", param_map{}), mod.value("dangle5_enthalpies", param_map{}),
        mod.value("dangle3_energies", param_map{}), mod.value("dangle3_enthalpies", param_map{}));

    return params;
}

void ModParams::warn_if_missing(const json& j, const std::string& key, const std::string& file) {
    if (!j.contains(key)) {
        PRINT_WARNING("modified_base missing required key '" + key + "' in file " + file);
    }
}

std::vector<modified_base_param> ModParams::load_modified_params(
    const std::vector<std::string>& paths) {
    std::vector<modified_base_param> params;

    for (const std::string& path : paths) {
        for (modified_base_param& param : load_modified_energy_parameters(path)) {
            const auto same_base = find_base(params, param.modified_base());
            if (same_base == params.end()) {
                params.push_back(std::move(param));  // letter not loaded yet: add it
            } else {
                *same_base = std::move(param);  // letter already loaded: overwrite it
            }
        }
    }

    return all_mod_params(std::move(params)).get_all_params();
}

}  // namespace knotergy