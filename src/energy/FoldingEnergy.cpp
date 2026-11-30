#include "energy/FoldingEnergy.hpp"

#include "energy/modified_bases/ModExternal.hpp"
#include "energy/modified_bases/ModHairpin.hpp"
#include "energy/modified_bases/ModInternal.hpp"
#include "energy/modified_bases/ModMultiloop.hpp"
#include "energy/rna_structure/RNAstructureUtils.hpp"
#include "energy/vienna/ViennaUtils.hpp"
#include "preprocessing/RNAProcessor.hpp"

#include <RNAstructure/eval/exterior.hpp>
#include <RNAstructure/eval/hairpin.hpp>
#include <RNAstructure/eval/internal.hpp>
#include <RNAstructure/eval/multibranch.hpp>

#include <utility>

namespace knotergy {

// before() and after() read Stacking as two bits: the 5' and the 3' nucleotide.
static_assert(static_cast<int>(rnastructure::Stacking::None) == 0 &&
                  static_cast<int>(rnastructure::Stacking::Dangle5) == 1 &&
                  static_cast<int>(rnastructure::Stacking::Dangle3) == 2 &&
                  static_cast<int>(rnastructure::Stacking::Mismatch) == 3,
              "FoldingEnergy relies on the values of Stacking");

FoldingEnergy::FoldingEnergy(const std::string& sequence, const AllParams& params)
    : FoldingEnergy(RNAProcessor::process_rna_sequence_only(RNAEntry(sequence, ""), params.mp_),
                    params) {}

FoldingEnergy::FoldingEnergy(ProcessedRNAEntry rna, const AllParams& params)
    : params_(params), pkp_(params.pkp_), rna_(std::move(rna)), size_(rna_.get_sequence().size()) {
    if (params.pk_energy_model_ != PKEnergyModel::DP09) {
        THROW_ERROR("Currently only supports the Dirks-Pierce pseudoknot model.");
    }

    if (params.pk_free_energy_model_ == PKFreeEnergyModel::ViennaRNA2) {
        use_vienna();
    } else {
        use_rnastructure();
    }
}

void FoldingEnergy::use_vienna() {
    const vrna_md_param& vp = params_.vp_;
    if (vp.p == nullptr) THROW_ERROR("The ViennaRNA parameters are not loaded.");

    functions_ = rna_.has_modified_bases() ? Functions::ViennaModified : Functions::Vienna;
    P_ = vp.p;
    closing_penalty_ = P_->MLclosing;
    unpaired_penalty_ = P_->MLbase;
    branch_penalty_ = P_->MLintern[1];

    for (int a = 0; a < 8; ++a) {
        rtype_[a] = static_cast<unsigned char>(vp.md.rtype[a]);
        for (int b = 0; b < 8; ++b) pair_[a][b] = static_cast<unsigned char>(vp.md.pair[a][b]);
    }

    const std::string& sequence = rna_.get_sequence();
    sequence_ = sequence.c_str();
    codes_.assign(size_ + 2, -1);
    modified_.assign(size_ + 2, 0);
    s_ = codes_.data() + 1;
    m_ = modified_.data() + 1;
    for (std::size_t k = 0; k < size_; ++k) {
        codes_[k + 1] = static_cast<std::int8_t>(ViennaUtils::fast_nucleotide_encode(sequence[k]));
    }
    if (functions_ == Functions::ViennaModified) {
        const std::vector<std::string_view>& symbols = rna_.get_modified_sequence();
        for (std::size_t k = 0; k < size_; ++k) {
            modified_[k + 1] = RNAProcessor::is_unmodified_base(symbols[k]) ? 0 : 1;
        }
    }
}

void FoldingEnergy::use_rnastructure() {
    const rnastructure_param& rsp = params_.rsp_;
    if (rsp.data.size() == 0) THROW_ERROR("The RNAstructure parameters are not loaded.");

    functions_ = Functions::RNAstructure;
    d_ = &rsp.data;
    // The simple multibranch rule; the tables are in tenths of kcal/mol.
    closing_penalty_ = 10 * d_->misc().efn2a;
    unpaired_penalty_ = 10 * d_->misc().efn2b;
    branch_penalty_ = 10 * d_->misc().efn2c;

    rs_codes_.assign(size_ + 3, rnastructure::kNoNucleotide);
    c_ = rs_codes_.data() + 2;
    for (std::size_t k = 0; k < size_; ++k) {
        rs_codes_[k + 2] = RNAstructureUtils::rnastructure_code(k, rna_.get_sequence(),
                                                                rna_.get_modified_sequence(), rsp);
    }

    run_.assign(size_, 1);
    for (std::size_t first = 0; first < size_;) {
        std::size_t last = first;
        while (last + 1 < size_ && c_[last + 1] == c_[first]) ++last;
        for (std::size_t k = first; k <= last; ++k) run_[k] = last - first + 1;
        first = last + 1;
    }
}

// ---------------- ViennaRNA's functions with the corrections of modified bases ----------------

int FoldingEnergy::mod_hairpin(std::size_t i, std::size_t j) const {
    // Only the closing pair and its two neighbors in the loop have corrections, and a hairpin
    // that cannot form has none.
    if (pair_type(i, j) == 0 || j - i - 1 < 3 || (m_[i] | m_[j] | m_[i + 1] | m_[j - 1]) == 0) {
        return vienna_hairpin(i, j);
    }
    bool is_inf = false;
    return ModHairpin::find_mod_hairpin_energy(
        i, j, rna_.get_sequence(), rna_.get_modified_sequence(), params_.vp_, params_.mp_, is_inf);
}

int FoldingEnergy::mod_internal(std::size_t i, std::size_t j, std::size_t k, std::size_t l) const {
    // Both pairs and their neighbors in the loop have corrections, if the two pairs can form.
    if ((m_[i] | m_[j] | m_[i + 1] | m_[j - 1] | m_[k] | m_[l] | m_[k - 1] | m_[l + 1]) == 0 ||
        pair_type(i, j) == 0 || pair_type(k, l) == 0) {
        return vienna_internal(i, j, k, l);
    }
    return ModInternal::find_mod_internal_energy(i, j, k, l, rna_.get_modified_sequence(),
                                                 rna_.get_sequence(), params_.vp_, params_.mp_);
}

int FoldingEnergy::mod_stem(Stem stem, std::size_t i, std::size_t j, Stacking stacking) const {
    const bool closing = stem == Stem::Closing;
    const std::size_t p = closing ? j : i;
    const std::size_t q = closing ? i : j;
    const unsigned int type = pair_type(p, q);
    const int n5 = before(p, stacking);
    const int n3 = after(q, stacking);
    // The pair and the nucleotides that stack on it have corrections, if the pair can form.
    const bool modified = (m_[i] | m_[j]) != 0 || (n5 >= 0 && m_[position(p) - 1] != 0) ||
                          (n3 >= 0 && m_[q + 1] != 0);
    if (!modified || type == 0) return vienna_stem(stem, i, j, stacking);

    // The functions of Knotergy's evaluator take the pair as a loop node.
    const LoopNode node(ClosedRegion(i, j));
    const std::vector<std::string_view>& symbols = rna_.get_modified_sequence();
    const vrna_md_param& vp = params_.vp_;
    return stem == Stem::External
               ? ModExternal::mod_exterior_stem(node, n5, n3, type, symbols, vp, params_.mp_)
               : ModMultiloop::mod_multibranch_stem(node, n5, n3, type, symbols, vp, params_.mp_,
                                                    closing);
}

// ---------------- RNAstructure's functions ----------------

int FoldingEnergy::rnastructure_hairpin(std::size_t i, std::size_t j) const {
    const rnastructure::Code* loop = c_ + position(i);
    // The nucleotides outside the pair that efn2 looks at; kNoNucleotide where the sequence
    // has none.
    return RNAstructureUtils::from_rnastructure(
        rnastructure::hairpin_energy(j - i - 1, loop, loop[-1], loop[-2], c_[j + 1], *d_));
}

int FoldingEnergy::rnastructure_internal(std::size_t i, std::size_t j, std::size_t k,
                                         std::size_t l) const {
    // A recursion asks for every pair of positions inside i-j, and most of them cannot pair.
    if (!d_->can_pair(c_[k], c_[l])) return INF;
    const std::size_t n1 = k - i - 1;
    const std::size_t n2 = j - l - 1;
    const std::size_t run = n1 + n2 == 1 ? run_[n1 == 1 ? i + 1 : j - 1] : 1;
    return RNAstructureUtils::from_rnastructure(rnastructure::internal_loop_energy(
        n1, n2, c_[i], c_[j], c_[k], c_[l], c_[i + 1], c_[j - 1], c_[k - 1], c_[l + 1],
        c_[position(i) - 1], c_[j + 1], c_[k + 1], c_[l - 1], run, *d_));
}

int FoldingEnergy::rnastructure_stem(Stem stem, std::size_t i, std::size_t j,
                                     Stacking stacking) const {
    // The loop's nucleotides before p and after q stack on the helix, where they exist.
    const std::size_t p = stem == Stem::Closing ? j : i;
    const std::size_t q = stem == Stem::Closing ? i : j;
    const rnastructure::Code n5 = c_[position(p) - 1];
    const rnastructure::Code n3 = c_[q + 1];
    unsigned int stacks = static_cast<unsigned int>(stacking);
    if (n5 == rnastructure::kNoNucleotide) stacks &= ~1U;
    if (n3 == rnastructure::kNoNucleotide) stacks &= ~2U;
    const Stacking existing = static_cast<Stacking>(stacks);
    // The nucleotides after p and before q are on the side of the helix: its next pair if
    // it has one. Outside the closing pair there may be none.
    const rnastructure::Code after_p = c_[p + 1];
    const rnastructure::Code before_q = c_[position(q) - 1];
    return RNAstructureUtils::from_rnastructure(
        stem == Stem::External ? rnastructure::exterior_stem_energy(c_[p], c_[q], after_p, before_q,
                                                                    n5, n3, existing, *d_)
                               : rnastructure::multibranch_stem_energy(
                                     c_[p], c_[q], after_p, before_q, n5, n3, existing, *d_));
}

}  // namespace knotergy
