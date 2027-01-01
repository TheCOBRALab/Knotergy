#include "RNAstructureParams.hpp"

#include "preprocessing/RNAProcessor.hpp"
#include "utils/common.hpp"

#include <RNAstructure/constants.hpp>
#include <RNAstructure/detail/files.hpp>
#include <RNAstructure/error.hpp>
#include <RNAstructure/params/parameter_set.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <utility>

namespace knotergy {

namespace {

bool is_path(const std::string& set) {
    return set.find_first_of(rnastructure::detail::kPathSeparators) != std::string::npos;
}

// pseudconst.dat is in RNAstructure's data_tables, and in params/RNAstructure/pseudoknot.
std::string pseudoknot_folder(const std::string& data_directory) {
    if (FileUtils::is_file(FileUtils::join_path(data_directory, "pseudconst.dat"))) {
        return data_directory;
    }
    return FileUtils::join_path(default_rnastructure_param_path(), "pseudoknot");
}

rnastructure_param load_resolved(const rnastructure::LoadOptions& options, ParamSourceInfo info) {
    rnastructure_param param;
    try {
        param.data = rnastructure::Datatable::load(options);
        param.pseudoknot =
            rnastructure::PseudoknotConstants::read(pseudoknot_folder(options.data_directory));
    } catch (const rnastructure::ParameterError& error) {
        THROW_ERROR(error.what());
    }

    info.label = "RNAstructure";
    info.resolved_path = options.data_directory;
    info.resolved_name = param.data.base().name();
    for (std::size_t i = 0; i < param.data.modification_count(); ++i) {
        info.resolved_name += " + " + param.data.modification_name(i);
    }
    for (const std::string& warning : param.data.warnings()) {
        info.messages.push_back(ParamMessage{warning, true});
    }
    param.set_source_info(info);
    return param;
}

// The unmodified base that a modified one stands for: what the tables fall back to or, for a
// modified base that the base set has itself, the one that pairs with the same bases.
std::string fallback_base(rnastructure::Code code, const rnastructure::Datatable& d) {
    for (const std::string& symbol : d.symbols(d.fallback(code))) {
        if (RNAProcessor::is_unmodified_base(symbol)) return symbol;
    }
    const std::array<const char*, 4> bases = {"A", "C", "G", "U"};
    for (const char* base : bases) {
        if (std::all_of(bases.begin(), bases.end(), [&](const char* partner) {
                return d.can_pair(code, d.code(partner)) ==
                       d.can_pair(d.code(base), d.code(partner));
            })) {
            return base;
        }
    }
    return "N";
}

}  // namespace

std::string resolve_rnastructure_set(const std::string& set) {
    if (set.empty()) THROW_ERROR("No RNAstructure parameter set was named.");
    if (is_path(set)) {
        if (!FileUtils::is_directory(set)) {
            THROW_ERROR("RNAstructure parameter folder \"" + set + "\" not found.");
        }
        return set;
    }
    const std::string root = default_rnastructure_param_path();
    try {
        return rnastructure::find_set_folder(root, set).directory;
    } catch (const rnastructure::ParameterError& error) {
        if (FileUtils::is_directory(set)) return set;  // a folder in the working directory
        THROW_ERROR(root.empty() ? "Knotergy's params/RNAstructure folder was not found."
                                 : error.what());
    }
}

rnastructure_param RNAstructureParams::load(const std::string& parameter_set,
                                            const std::vector<std::string>& modifications,
                                            double temperature, bool keep_37C_without_enthalpies) {
    rnastructure::LoadOptions options;
    options.data_directory =
        resolve_rnastructure_set(parameter_set.empty() ? kDefaultRNAstructureSet : parameter_set);
    options.temperature = temperature + rnastructure::kCelsiusToKelvin;
    options.missing_enthalpy = keep_37C_without_enthalpies
                                   ? rnastructure::MissingEnthalpy::KeepFreeEnergy
                                   : rnastructure::MissingEnthalpy::Fail;

    // RNAstructure's data_tables hold every set: modifications it has come from there too.
    std::vector<std::string> shared;
    try {
        shared = rnastructure::list_parameter_sets(options.data_directory);
    } catch (const rnastructure::ParameterError&) {
        // reported when the tables are read
    }
    for (const std::string& name : modifications) {
        rnastructure::Modification modification;
        if (shared.size() > 1 && !is_path(name) &&
            std::find(shared.begin(), shared.end(), name) != shared.end()) {
            modification.alphabet = name;
        } else {
            modification.directory = resolve_rnastructure_set(name);
        }
        options.modifications.push_back(std::move(modification));
    }

    ParamSourceInfo info;
    info.requested_path = parameter_set;
    info.status = parameter_set.empty() ? ParamStatus::Defaulted : ParamStatus::LoadedUserFile;
    return load_resolved(options, std::move(info));
}

rnastructure_param RNAstructureParams::load(rnastructure::LoadOptions options) {
    ParamSourceInfo info;
    info.requested_path = options.data_directory;
    info.status = ParamStatus::LoadedUserFile;
    if (options.data_directory.empty()) {
        options.data_directory = resolve_rnastructure_set(kDefaultRNAstructureSet);
        info.status = ParamStatus::Defaulted;
    }
    return load_resolved(options, std::move(info));
}

all_mod_params RNAstructureParams::modified_bases(const rnastructure_param& params) {
    const rnastructure::Datatable& d = params.data;
    std::vector<modified_base_param> bases;
    for (std::size_t c = 0; c < d.size(); ++c) {
        const auto code = static_cast<rnastructure::Code>(c);
        if (d.is_linker(code) || d.is_non_interacting(code)) continue;

        std::vector<std::string> symbols;
        std::string listed;
        for (const std::string& symbol : d.symbols(code)) {
            // code() only gives the base back when the symbol stands for this one alone
            if (RNAProcessor::is_unmodified_base(symbol) || d.is_single_symbol(symbol) ||
                d.code(symbol) != code) {
                continue;
            }
            symbols.push_back(symbol);
            listed += (listed.empty() ? "" : ", ") + symbol;
        }
        for (const std::string& symbol : symbols) {
            bases.emplace_back(d.origin(code) + " (" + listed + ")", fallback_base(code, d),
                               symbol);
        }
    }
    return bases;
}

}  // namespace knotergy
