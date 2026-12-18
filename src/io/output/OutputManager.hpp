#pragma once

#include "io/parameters/AllParams.hpp"

#include <RNAstructure/constants.hpp>

#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

namespace knotergy {

class OutputManager {
   public:
    static constexpr std::string_view version() { return "0.4.0-dev"; }

    static void print_banner() {
        std::cout << R"(                                    
  ▄▄▄▄   ▄▄▄                                      
 █▀ ██  ██               █▄                       
    ██ ██    ▄          ▄██▄      ▄        ▄      
    █████    ████▄ ▄███▄ ██ ▄█▀█▄ ████▄▄████ ██ ██
    ██ ██▄   ██ ██ ██ ██ ██ ██▄█▀ ██   ██ ██ ██▄██
  ▀██▀  ▀██▄▄██ ▀█▄▀███▀▄██▄▀█▄▄▄▄█▀   ▀████▄▄▀██▀
                                          ██   ██ 
                                        ▀▀▀  ▀▀▀  
)";
        std::cout << "Version " << version() << "\n\n";
    }

    static void print_version() { std::cout << "Knotergy " << version() << '\n'; }

    static void print_parameter_report(const AllParams& params, bool efn2_correction) {
        constexpr int W = 18;
        const bool is_vienna = params.pk_free_energy_model_ == PKFreeEnergyModel::ViennaRNA2;
        const pk_param& pk_params = params.pkp_;

        print_version();

        std::cout << "------------------------------------------------\n";
        if (is_vienna) {
            const vrna_md_param& vienna_params = params.vp_;
            std::cout << "Parameters at " << vienna_params.md.temperature << "°C and "
                      << vienna_params.md.salt << " M salt\n";

            std::cout << std::left << std::setw(W)
                      << "Pseudoknot-free:" << vienna_params.get_source_info().resolved_name
                      << " (Dangle Model: " << vienna_params.md.dangles << ")\n";
        } else {
            const rnastructure::Datatable& data = params.rsp_.data;
            std::cout << "Parameters at " << data.temperature() - rnastructure::kCelsiusToKelvin
                      << "°C\n";

            std::cout << std::left << std::setw(W) << "Pseudoknot-free:" << data.base().name()
                      << " (RNAstructure)\n";
        }

        std::cout << std::left << std::setw(W) << "Pseudoknot:" << pk_params.name
                  << " (Round Method: " << static_cast<int>(pk_params.round) << " ("
                  << pk_params.round << "))\n";

        // RNAstructure's sets have several symbols for some bases (m6A is M and 6). Each has an
        // entry, with the same name.
        std::vector<std::string> modified_bases;
        for (const auto& param : params.mp_.get_all_params()) {
            if (is_vienna || modified_bases.empty() || modified_bases.back() != param.name()) {
                modified_bases.push_back(param.name());
            }
        }

        std::cout << std::left << std::setw(W)
                  << "Modified bases:" << std::to_string(modified_bases.size()) + " loaded"
                  << (modified_bases.empty() ? " (use -m to load)" : "") << '\n';

        if (efn2_correction) {
            std::cout << std::left << std::setw(W) << "efn2 correction" << "Enabled\n";
        }

        if (!modified_bases.empty()) {
            std::cout << "\nModified bases\n";
            std::cout << "------------------------------------------------\n";

            for (const std::string& name : modified_bases) {
                std::cout << "- " << name << '\n';
            }
        }

        std::cout << '\n';
    }
};

}  // namespace knotergy