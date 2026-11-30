#pragma once

#include "io/parameters/AllParams.hpp"
#include "preprocessing/ProcessedRNAEntry.hpp"
#include "utils/common.hpp"

#include <RNAstructure/eval/stacking.hpp>
#include <ViennaRNA/eval/exterior.hpp>
#include <ViennaRNA/eval/hairpin.hpp>
#include <ViennaRNA/eval/internal.hpp>
#include <ViennaRNA/eval/multibranch.hpp>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace knotergy {

/**
 * @brief The loop energies of one sequence, for a program that predicts structures.
 *
 * A folding algorithm asks for the energy of a loop millions of times, for positions of a
 * sequence that never changes. So this class is given the sequence and the parameters once, and
 * its functions only take positions:
 *
 * @code
 *   knotergy::AllParams params(mod, pk, vienna, rnastructure, pk_free_model, pk_model);
 *   knotergy::FoldingEnergy energy(sequence, params);
 *   if (energy.can_pair(i, j)) e = energy.hairpin(i, j);
 * @endcode
 *
 * The constructor reads the energy models from the parameters, encodes the sequence and finds
 * its modified bases. The caller never chooses between ViennaRNA's and RNAstructure's functions
 * and never looks at a modified base: every function below answers for the model that was
 * selected. With ViennaRNA's functions and no modified base in the sequence, a call is the
 * ViennaRNA function itself, inlined into the caller's loop.
 *
 * Which nucleotides stack on the end of a helix is the caller's choice, the dangle model of its
 * recursion: 0 asks for Stacking::None, 2 for Stacking::Mismatch, and 1 takes the lowest energy
 * over all four with every nucleotide stacking at most once. The parameters should be loaded
 * with a dangle model other than 0, for which ViennaRNA empties its terminal mismatch tables.
 *
 * What a recursion can use of each model:
 * - PKFreeEnergyModel::ViennaRNA2: everything. Modified bases get the corrections of the JSON
 *   parameters, as in the rest of Knotergy.
 * - PKFreeEnergyModel::efn2 and enf2Simple: RNAstructure's tables, with the simple multibranch
 *   rule (an offset, a penalty per unpaired nucleotide and one per helix) and without helices
 *   that stack on each other. efn2's other multibranch terms and its coaxial stacking depend on
 *   a loop as a whole, so no recursion over pairs of positions can minimize them. With dangle
 *   model 1, which is RNAstructure's rule, the result is the energy that
 *   RNAstructureFunctions::multibranch_energy and external_energy calculate with
 *   MultibranchRule::Simple and CoaxialStacking::Off.
 * - PKEnergyModel::DP09: its penalties (pk()) and its two multipliers (pk_stack(),
 *   pk_internal()). Hajdin's model is not a sum over the loops of a pseudoknot, so the
 *   constructor refuses it.
 *
 * Conventions: positions are 0-based, i < j, and nothing is checked, so that the functions are
 * as fast as the tables they read. Energies are in centicalories, and INF for a loop the model
 * does not allow. The parameters have to outlive the object.
 */
class FoldingEnergy {
   public:
    /// Which unpaired nucleotides stack on the end of a helix in an external or multibranch loop:
    /// None, Dangle5 (the nucleotide before the helix), Dangle3 (the one after it) or Mismatch
    /// (both).
    using Stacking = rnastructure::Stacking;

    /// @param sequence The sequence as the user wrote it: modified bases are found here.
    FoldingEnergy(const std::string& sequence, const AllParams& params);

    /// @param rna A processed sequence, with or without a structure (see RNAProcessor).
    FoldingEnergy(ProcessedRNAEntry rna, const AllParams& params);

    FoldingEnergy(const FoldingEnergy&) = delete;
    FoldingEnergy& operator=(const FoldingEnergy&) = delete;

    /// Number of nucleotides. A modified base can take several bytes of the input, so this is
    /// not always the length of the string.
    [[nodiscard]] std::size_t size() const noexcept { return size_; }

    /// The sequence as it was given, and as Knotergy read it.
    [[nodiscard]] const ProcessedRNAEntry& rna() const noexcept { return rna_; }

    /// Whether nucleotides i and j can form a base pair.
    [[nodiscard]] bool can_pair(std::size_t i, std::size_t j) const noexcept {
        if (functions_ == Functions::RNAstructure) return d_->can_pair(c_[i], c_[j]);
        return pair_type(i, j) != 0;
    }

    /// The hairpin loop closed by pair i-j. INF when i and j cannot pair or are too close.
    [[nodiscard]] int hairpin(std::size_t i, std::size_t j) const {
        if (functions_ == Functions::Vienna) return vienna_hairpin(i, j);
        if (functions_ == Functions::ViennaModified) return mod_hairpin(i, j);
        return rnastructure_hairpin(i, j);
    }

    /// The loop between pair i-j and pair k-l inside it (i < k < l < j): a stack, a bulge or an
    /// internal loop.
    [[nodiscard]] int internal(std::size_t i, std::size_t j, std::size_t k, std::size_t l) const {
        if (functions_ == Functions::Vienna) return vienna_internal(i, j, k, l);
        if (functions_ == Functions::ViennaModified) return mod_internal(i, j, k, l);
        return rnastructure_internal(i, j, k, l);
    }

    /**
     * @brief A helix that starts with pair i-j in the external loop, with what stacks on its end.
     *
     * The end of the helix (terminal AU/GU penalty, or RNAstructure's helix end) plus the
     * dangling end or terminal mismatch that @p stacking names: nucleotide i - 1 is the 5'
     * dangle, j + 1 the 3' dangle. A nucleotide that does not exist (before the first or after
     * the last of the sequence) does not stack, so Stacking::Mismatch is "both, where they
     * exist", which is what dangle model 2 needs.
     */
    [[nodiscard]] int external_stem(std::size_t i, std::size_t j, Stacking stacking) const {
        return stem_energy(Stem::External, i, j, stacking);
    }

    /// A helix that starts with pair i-j and branches off a multibranch loop: external_stem()
    /// with the terminal mismatches of multibranch loops, plus multibranch_branch_penalty().
    [[nodiscard]] int multibranch_stem(std::size_t i, std::size_t j, Stacking stacking) const {
        return stem_energy(Stem::Multibranch, i, j, stacking);
    }

    /// The pair i-j that closes a multibranch loop, as one of the helices of that loop. It is
    /// seen from inside: nucleotide j - 1 is its 5' dangle and i + 1 its 3' dangle.
    /// multibranch_closing_penalty() is not included.
    [[nodiscard]] int multibranch_closing_stem(std::size_t i, std::size_t j,
                                               Stacking stacking) const {
        return stem_energy(Stem::Closing, i, j, stacking);
    }

    /// The energy of a multibranch loop is multibranch_closing_penalty()
    /// + multibranch_unpaired_penalty() per unpaired nucleotide (one that stacks included)
    /// + multibranch_closing_stem() + multibranch_stem() of every branch.
    [[nodiscard]] int multibranch_closing_penalty() const noexcept { return closing_penalty_; }
    [[nodiscard]] int multibranch_unpaired_penalty() const noexcept { return unpaired_penalty_; }

    /// What a branch of a multibranch loop costs before anything that depends on its first
    /// pair. multibranch_stem() includes it. A branch that is a pseudoknot has only this.
    [[nodiscard]] int multibranch_branch_penalty() const noexcept { return branch_penalty_; }

    /// The penalties of the pseudoknot model (Dirks & Pierce).
    [[nodiscard]] const pk_param& pk() const noexcept { return pkp_; }

    /// A stack that spans a band of a pseudoknot: @p energy, the energy of that stack outside of
    /// a pseudoknot (internal(i, j, i + 1, j - 1)), times pk_stack_x. Rounded as the pseudoknot
    /// parameters say; RoundMethod::None rounds like Bankers, since the result is an integer.
    [[nodiscard]] int pk_stack(int energy) const { return scaled(energy, pkp_.pk_stack_x); }

    /// A bulge or internal loop that spans a band: @p energy times pk_internal_x.
    [[nodiscard]] int pk_internal(int energy) const { return scaled(energy, pkp_.pk_internal_x); }

   private:
    // Whose functions answer, chosen once in the constructor. Each has its own functions below:
    //   Vienna          vienna_...         ViennaRNA's
    //   ViennaModified  mod_...            ViennaRNA's with the corrections of modified bases,
    //                                      for a sequence that has some
    //   RNAstructure    rnastructure_...   RNAstructure's
    enum class Functions : unsigned char { Vienna, ViennaModified, RNAstructure };

    // The helix of pair i-j as a loop sees it: in the external loop, as a branch of a multibranch
    // loop, or as the pair that closes one. The loop reaches the helix at p and leaves it at q:
    // p = i and q = j, but p = j and q = i for the closing pair, which is seen from inside.
    enum class Stem { External, Multibranch, Closing };

    [[nodiscard]] int stem_energy(Stem stem, std::size_t i, std::size_t j,
                                  Stacking stacking) const {
        if (functions_ == Functions::Vienna) return vienna_stem(stem, i, j, stacking);
        if (functions_ == Functions::ViennaModified) return mod_stem(stem, i, j, stacking);
        return rnastructure_stem(stem, i, j, stacking);
    }

    // ---------------- ViennaRNA's functions ----------------
    // Inline: with them, a call is part of the caller's loop.
    [[nodiscard]] unsigned int pair_type(std::size_t i, std::size_t j) const noexcept {
        return pair_[s_[i]][s_[j]];
    }

    // The nucleotide before position k if it is to stack as a 5' dangle, and the one after it as
    // a 3' dangle. -1 otherwise, also when there is no such nucleotide.
    [[nodiscard]] int before(std::size_t k, Stacking stacking) const noexcept {
        return (static_cast<unsigned int>(stacking) & 1U) ? s_[position(k) - 1] : -1;
    }
    [[nodiscard]] int after(std::size_t k, Stacking stacking) const noexcept {
        return (static_cast<unsigned int>(stacking) & 2U) ? s_[position(k) + 1] : -1;
    }

    [[nodiscard]] int vienna_hairpin(std::size_t i, std::size_t j) const {
        const unsigned int type = pair_type(i, j);
        if (type == 0) return INF;
        return viennarna::vrna_E_hairpin(static_cast<unsigned int>(j - i - 1), type, s_[i + 1],
                                         s_[j - 1], sequence_ + i, P_);
    }

    [[nodiscard]] int vienna_internal(std::size_t i, std::size_t j, std::size_t k,
                                      std::size_t l) const {
        return viennarna::vrna_E_internal(static_cast<unsigned int>(k - i - 1),
                                          static_cast<unsigned int>(j - l - 1), pair_type(i, j),
                                          rtype_[pair_type(k, l)], s_[i + 1], s_[j - 1], s_[k - 1],
                                          s_[l + 1], P_);
    }

    [[nodiscard]] int vienna_stem(Stem stem, std::size_t i, std::size_t j,
                                  Stacking stacking) const {
        const std::size_t p = stem == Stem::Closing ? j : i;
        const std::size_t q = stem == Stem::Closing ? i : j;
        const unsigned int type = pair_type(p, q);
        const int n5 = before(p, stacking);
        const int n3 = after(q, stacking);
        return stem == Stem::External ? viennarna::vrna_E_exterior_stem(type, n5, n3, P_)
                                      : viennarna::vrna_E_multibranch_stem(type, n5, n3, P_);
    }

    // ---------------- ViennaRNA's functions with the corrections of modified bases -------------
    [[nodiscard]] int mod_hairpin(std::size_t i, std::size_t j) const;
    [[nodiscard]] int mod_internal(std::size_t i, std::size_t j, std::size_t k,
                                   std::size_t l) const;
    [[nodiscard]] int mod_stem(Stem stem, std::size_t i, std::size_t j, Stacking stacking) const;

    // ---------------- RNAstructure's functions ----------------
    [[nodiscard]] int rnastructure_hairpin(std::size_t i, std::size_t j) const;
    [[nodiscard]] int rnastructure_internal(std::size_t i, std::size_t j, std::size_t k,
                                            std::size_t l) const;
    [[nodiscard]] int rnastructure_stem(Stem stem, std::size_t i, std::size_t j,
                                        Stacking stacking) const;

    [[nodiscard]] int scaled(int energy, double multiplier) const {
        if (energy >= INF) return INF;
        const double e = multiplier * energy;
        switch (pkp_.round) {
            case RoundMethod::RoundToNearest: return static_cast<int>(std::lround(e));
            case RoundMethod::RoundDown:      return static_cast<int>(std::floor(e));
            case RoundMethod::RoundUp:        return static_cast<int>(std::ceil(e));
            case RoundMethod::Truncate:       return static_cast<int>(e);
            default:                          return static_cast<int>(std::lrint(e));
        }
    }

    // Positions are unsigned, and the arrays below have entries before position 0.
    [[nodiscard]] static constexpr std::ptrdiff_t position(std::size_t k) noexcept {
        return static_cast<std::ptrdiff_t>(k);
    }

    void use_vienna();
    void use_rnastructure();

    const AllParams& params_;
    const pk_param& pkp_;
    const ProcessedRNAEntry rna_;
    const std::size_t size_;
    Functions functions_ = Functions::Vienna;
    int closing_penalty_ = 0;
    int unpaired_penalty_ = 0;
    int branch_penalty_ = 0;

    // ViennaRNA: the scaled parameters, the pair types of two codes, and the sequence
    viennarna::vrna_param_t* P_ = nullptr;
    unsigned char pair_[8][8] = {};
    unsigned char rtype_[8] = {};
    const char* sequence_ = nullptr;       // without modifications; special hairpins are looked up
    std::vector<std::int8_t> codes_;       // encoded, with -1 before the first and after the last
    const std::int8_t* s_ = nullptr;       // s_[k] is the code of nucleotide k, k = -1 ... size()
    std::vector<unsigned char> modified_;  // 1 for a modified base, padded like codes_
    const unsigned char* m_ = nullptr;

    // RNAstructure: the tables, the sequence in their codes, and for every nucleotide how many
    // identical ones in a row it is one of (a single bulged nucleotide can sit at any of them)
    const rnastructure::Datatable* d_ = nullptr;
    std::vector<rnastructure::Code> rs_codes_;  // kNoNucleotide at -2, -1 and size()
    const rnastructure::Code* c_ = nullptr;
    std::vector<std::size_t> run_;
};

}  // namespace knotergy
