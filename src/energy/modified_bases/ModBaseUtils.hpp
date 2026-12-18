#pragma once
#include "energy/vienna/ViennaFunctions.hpp"
#include "energy/vienna/ViennaUtils.hpp"
#include "preprocessing/RNAProcessor.hpp"
#include "utils/common.hpp"

#include <ViennaRNA/eval/exterior.hpp>
#include <ViennaRNA/eval/multibranch.hpp>

#include <initializer_list>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace knotergy {
/**
 * @brief Enumeration of modified base energy lookup types.
 *
 * Specifies which type of energy parameter to look up for modified bases.
 */
enum class ModLookup { Stacking, TerminalAU, Mismatch, Dangle5, Dangle3 };

/**
 * @brief Energies of sequences with modified bases.
 *
 * The JSON files only have some of the energies. get_mod_energy() is the one place that chooses
 * between the modified and the unmodified energy; every other function goes through it.
 *
 * is_closing: the pair i-j closes the loop, so it is read from inside, as j-i with j - 1 and i + 1
 * next to it.
 */
class ModBaseUtils {
   public:
    /**
     * @brief Get the modified energy of a few bases, or unmod_energy if there is none.
     *
     * @param indices Positions of the bases, in the order of the keys in the JSON files.
     * @param lookup_type Type of energy lookup (Stacking, TerminalAU, etc.).
     * @param unmod_energy The unmodified energy to use as fallback.
     * @param mod_sequence The modified RNA sequence (grapheme views); empty without modified bases.
     * @param mp Modified base parameters.
     * @param temperature Temperature in Celsius, for values that have an enthalpy.
     * @return Energy value in centicalories.
     */
    [[nodiscard]] static int get_mod_energy(std::initializer_list<std::size_t> indices,
                                            ModLookup lookup_type, int unmod_energy,
                                            const std::vector<std::string_view>& mod_sequence,
                                            const all_mod_params& mp, double temperature) {
        if (mod_sequence.empty()) return unmod_energy;

        for (std::size_t idx : indices) {
            if (idx >= mod_sequence.size()) {
                THROW_ERROR("Index " + std::to_string(idx) +
                            " is out of bounds for modified sequence of size " +
                            std::to_string(mod_sequence.size()));
            }
        }

        // Look for the key in the parameters of each modified base in it
        for (std::size_t idx : indices) {
            if (RNAProcessor::is_unmodified_base(mod_sequence[idx])) continue;

            std::string key;
            for (std::size_t k : indices) key.append(mod_sequence[k]);

            const std::string mod_base(mod_sequence[idx]);
            const modified_base_param* param = mp.get_modified_base_param(mod_base);
            if (!param) {
                THROW_ERROR("Modified base '" + mod_base +
                            "' found in sequence but no parameters provided for it.");
            }

            const param_map* energy_lookup = nullptr;
            const param_map* enthalpy_lookup = nullptr;
            switch (lookup_type) {
                case ModLookup::Stacking:
                    energy_lookup = &param->stacking_energies();
                    enthalpy_lookup = &param->stacking_enthalpies();
                    break;
                case ModLookup::TerminalAU:
                    energy_lookup = &param->terminal_energies();
                    enthalpy_lookup = &param->terminal_enthalpies();
                    break;
                case ModLookup::Mismatch:
                    energy_lookup = &param->mismatch_energies();
                    enthalpy_lookup = &param->mismatch_enthalpies();
                    break;
                case ModLookup::Dangle5:
                    energy_lookup = &param->dangle5_energies();
                    enthalpy_lookup = &param->dangle5_enthalpies();
                    break;
                case ModLookup::Dangle3:
                    energy_lookup = &param->dangle3_energies();
                    enthalpy_lookup = &param->dangle3_enthalpies();
                    break;
                default:
                    THROW_ERROR("Invalid ModLookup type: " +
                                std::to_string(static_cast<int>(lookup_type)));
            }

            auto it = energy_lookup->find(key);
            if (it == energy_lookup->end()) continue;

            // Truncated like in ViennaRNA, not rounded: -2.03 becomes -202
            int mod_energy = static_cast<int>(it->second * 100);
            auto enthalpy_it = enthalpy_lookup->find(key);
            if (enthalpy_it != enthalpy_lookup->end()) {
                int h = static_cast<int>(enthalpy_it->second * 100);
                mod_energy =
                    static_cast<int>(h - (h - mod_energy) * ((temperature + 273.15) / 310.15));
            }
            return mod_energy;
        }

        return unmod_energy;
    }

    /// The same for one term of pair i-j: the key is made from the pair and its neighbours.
    [[nodiscard]] static int get_mod_energy(std::size_t i, std::size_t j, ModLookup lookup_type,
                                            int unmod_energy,
                                            const std::vector<std::string_view>& mod_sequence,
                                            const all_mod_params& mp, double temperature,
                                            bool is_closing = false) {
        if (is_closing) std::swap(i, j);

        const auto lookup = [&](std::initializer_list<std::size_t> indices) {
            return get_mod_energy(indices, lookup_type, unmod_energy, mod_sequence, mp,
                                  temperature);
        };
        // Key orientation is intentionally flipped
        // https://github.com/ViennaRNA/ViennaRNA/blob/2d5a5c364a801da075c42d51bfe2a4e02d1317ad/src/ViennaRNA/constraints/sc_cb_mod_parser.c#L385-L389
        switch (lookup_type) {
            case ModLookup::TerminalAU: return lookup({i, j});
            case ModLookup::Mismatch:   return lookup({j, j + 1, i, i - 1});
            case ModLookup::Dangle5:    return lookup({j, i, i - 1});
            case ModLookup::Dangle3:    return lookup({j, i, j + 1});
            default:                    THROW_ERROR("A stack has two pairs, use ModStack.");
        }
    }

    /// The 5' dangle of pair i-j
    [[nodiscard]] static int get_dangle5_energy(std::size_t i, std::size_t j,
                                                const ProcessedRNAEntry& pRNA,
                                                const vrna_md_param& vp, const all_mod_params& mp,
                                                bool is_closing = false) {
        if (is_closing) std::swap(i, j);
        const std::string& sequence = pRNA.get_sequence();
        unsigned int type = ViennaUtils::get_pair_type(sequence[i], sequence[j], vp.md);
        int n5d = ViennaUtils::fast_nucleotide_encode(sequence[i - 1]);
        return get_mod_energy(i, j, ModLookup::Dangle5, vp.p->dangle5[type][n5d],
                              pRNA.get_modified_sequence(), mp, vp.md.temperature);
    }

    /// The 3' dangle of pair i-j
    [[nodiscard]] static int get_dangle3_energy(std::size_t i, std::size_t j,
                                                const ProcessedRNAEntry& pRNA,
                                                const vrna_md_param& vp, const all_mod_params& mp,
                                                bool is_closing = false) {
        if (is_closing) std::swap(i, j);
        const std::string& sequence = pRNA.get_sequence();
        unsigned int type = ViennaUtils::get_pair_type(sequence[i], sequence[j], vp.md);
        int n3d = ViennaUtils::fast_nucleotide_encode(sequence[j + 1]);
        return get_mod_energy(i, j, ModLookup::Dangle3, vp.p->dangle3[type][n3d],
                              pRNA.get_modified_sequence(), mp, vp.md.temperature);
    }

    /// The terminal mismatch of pair i-j in an external or multibranch loop
    [[nodiscard]] static int get_mismatch_energy(std::size_t i, std::size_t j,
                                                 const ProcessedRNAEntry& pRNA,
                                                 const vrna_md_param& vp, const all_mod_params& mp,
                                                 bool is_external = false,
                                                 bool is_closing = false) {
        if (is_closing) std::swap(i, j);
        const std::string& sequence = pRNA.get_sequence();
        unsigned int type = ViennaUtils::get_pair_type(sequence[i], sequence[j], vp.md);
        int n5d = ViennaUtils::fast_nucleotide_encode(sequence[i - 1]);
        int n3d = ViennaUtils::fast_nucleotide_encode(sequence[j + 1]);
        int unmod_energy =
            is_external ? vp.p->mismatchExt[type][n5d][n3d] : vp.p->mismatchM[type][n5d][n3d];
        return get_mod_energy(i, j, ModLookup::Mismatch, unmod_energy, pRNA.get_modified_sequence(),
                              mp, vp.md.temperature);
    }

    /**
     * @brief Energy of a stem in an external or multibranch loop, for every dangle model.
     *
     * The same sum as ViennaRNA's vrna_E_exterior_stem and vrna_E_multibranch_stem.
     *
     * @param type Pair type as the loop sees the pair, so reversed with is_closing.
     * @param n5d Nucleotide that dangles on the 5' side, -1 if none does.
     * @param n3d Nucleotide that dangles on the 3' side, -1 if none does.
     */
    [[nodiscard]] static int get_stem_energy(std::size_t i, std::size_t j, unsigned int type,
                                             int n5d, int n3d,
                                             const std::vector<std::string_view>& mod_sequence,
                                             const vrna_md_param& vp, const all_mod_params& mp,
                                             bool is_external, bool is_closing = false) {
        if (mod_sequence.empty()) {
            return is_external ? viennarna::vrna_E_exterior_stem(type, n5d, n3d, vp.p)
                               : viennarna::vrna_E_multibranch_stem(type, n5d, n3d, vp.p);
        }

        const viennarna::vrna_param_t* P = vp.p;
        const auto modified = [&](ModLookup lookup_type, int unmod_energy) {
            return get_mod_energy(i, j, lookup_type, unmod_energy, mod_sequence, mp,
                                  vp.md.temperature, is_closing);
        };

        int energy = modified(ModLookup::TerminalAU, type > 2 ? P->TerminalAU : 0);
        if (!is_external) energy += P->MLintern[type];

        if (n5d >= 0 && n3d >= 0) {
            energy += modified(ModLookup::Mismatch, is_external ? P->mismatchExt[type][n5d][n3d]
                                                                : P->mismatchM[type][n5d][n3d]);
        } else if (n5d >= 0) {
            energy += modified(ModLookup::Dangle5, P->dangle5[type][n5d]);
        } else if (n3d >= 0) {
            energy += modified(ModLookup::Dangle3, P->dangle3[type][n3d]);
        }
        return energy;
    }

    // ViennaRNA returns the energy of a hairpin or internal loop as one number, so for those the
    // two functions below return what a modified base adds to it (0 if nothing is modified).

    /// Correction to the terminal AU penalty of pair i-j
    [[nodiscard]] static int loop_terminal_diff(std::size_t i, std::size_t j,
                                                const std::string& sequence,
                                                const std::vector<std::string_view>& mod_sequence,
                                                const vrna_md_param& vp, const all_mod_params& mp) {
        int terminal = ViennaFunctions::terminal_energy(i, j, sequence, vp);
        return get_mod_energy(i, j, ModLookup::TerminalAU, terminal, mod_sequence, mp,
                              vp.md.temperature) -
               terminal;
    }

    /// Correction to the terminal mismatch of pair i-j
    [[nodiscard]] static int loop_mismatch_diff(std::size_t i, std::size_t j,
                                                const std::string& sequence,
                                                const std::vector<std::string_view>& mod_sequence,
                                                const vrna_md_param& vp, const all_mod_params& mp,
                                                bool is_closing) {
        if (is_closing) std::swap(i, j);
        unsigned int type = ViennaUtils::get_pair_type(sequence[i], sequence[j], vp.md);
        int n5 = ViennaUtils::fast_nucleotide_encode(sequence[i - 1]);
        int n3 = ViennaUtils::fast_nucleotide_encode(sequence[j + 1]);
        // ViennaRNA zeroes p->mismatchM under dangle model 0,
        // vp.multiloop_mismatch() returns the correct baseline for all dangle models
        int mismatch = vp.multiloop_mismatch(type, n5, n3);
        return get_mod_energy(i, j, ModLookup::Mismatch, mismatch, mod_sequence, mp,
                              vp.md.temperature) -
               mismatch;
    }
};
}  // namespace knotergy
