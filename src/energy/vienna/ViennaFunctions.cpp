
#include "ViennaFunctions.hpp"

#include <ViennaRNA/eval/hairpin.hpp>
#include <ViennaRNA/eval/internal.hpp>
#include <ViennaRNA/model.hpp>
#include <ViennaRNA/sequences/alphabet.hpp>
#include <ViennaRNA/utils/basic.hpp>

namespace viennarna = thermorna::viennarna;

namespace knotergy {

// --------------------------------------------
//               Stack Energy
// --------------------------------------------
int ViennaFunctions::stack_energy(std::size_t i, std::size_t j, std::size_t ci, std::size_t cj,
                                  const std::string& sequence, const vrna_md_param& vp) {
    // c = child or nested base pair
    unsigned int type = ViennaUtils::get_pair_type(sequence[i], sequence[j], vp.md);
    unsigned int child_type = ViennaUtils::reverse_pair_type(sequence[ci], sequence[cj], vp.md);

    int salt_stack_correction = vp.p->SaltStack;
    return vp.p->stack[type][child_type] + salt_stack_correction;
}

// --------------------------------------------
//             Hairpin Energy
// --------------------------------------------
int ViennaFunctions::hairpin_energy(std::size_t i, std::size_t j, const std::string& sequence,
                                    bool& is_inf, const vrna_md_param& vp) {
    if (j <= i || j >= sequence.size()) {
        THROW_ERROR("Invalid indices for hairpin energy calculation: i = " + std::to_string(i) +
                    ", j = " + std::to_string(j));
    }

    // loop size
    unsigned int size = static_cast<unsigned int>(j - i - 1);

    // Max size for hairpin loop is 30 in ViennaRNA
    if (size <= 30 && vp.p->hairpin[size] == INF) {
        PRINT_WARNING("Hairpin loop size is too small (usually < 3). Infinite Energy. Pairing: " +
                      std::string(1, sequence[i]) + "-" + std::string(1, sequence[j]) +
                      " i: " + std::to_string(i) + ", j: " + std::to_string(j));
        is_inf = true;
        return INF;
    }

    unsigned int pair_type = ViennaUtils::get_pair_type(sequence[i], sequence[j], vp.md);
    int si1 = ViennaUtils::fast_nucleotide_encode(sequence[i + 1]);
    int sj1 = ViennaUtils::fast_nucleotide_encode(sequence[j - 1]);

    // If loop size < 7, you MUST pass the loop sequence substring
    // https://github.com/ViennaRNA/ViennaRNA/blob/219394580aec203a9d6f0d5450021e22642d5a83/src/ViennaRNA/eval/hairpin.h#L78C1-L81C94
    const char* loop_seq = nullptr;
    std::string loop_subseq;
    if (size < 7) {
        loop_subseq = sequence.substr(i, size + 2);  // length == size
        loop_seq = loop_subseq.c_str();              // temporary c-string
    }

    return viennarna::vrna_E_hairpin(size, pair_type, si1, sj1, loop_seq, vp.p);
}

// --------------------------------------------
//            Internal Loop Energy
// --------------------------------------------
int ViennaFunctions::internal_loop_energy(std::size_t i, std::size_t j, std::size_t ci,
                                          std::size_t cj, const std::string& sequence,
                                          const vrna_md_param& vp) {
    // c = child or nested bp

    if (j <= i || cj <= ci || ci <= i || j <= cj || j >= sequence.size()) {
        THROW_ERROR("Invalid indices for internal loop energy calculation.");  // Add i, j, ci, cj
                                                                               // to message
    }

    unsigned int n1 = static_cast<unsigned int>(ci - i - 1);  // unpaired bases 5' side
    unsigned int n2 = static_cast<unsigned int>(j - cj - 1);  // unpaired bases 3' side
    unsigned int type1 = ViennaUtils::get_pair_type(sequence[i], sequence[j], vp.md);
    unsigned int type2 = ViennaUtils::reverse_pair_type(sequence[ci], sequence[cj], vp.md);
    int si1 = ViennaUtils::fast_nucleotide_encode(sequence[i + 1]);   // 5' nt of closing
    int sj1 = ViennaUtils::fast_nucleotide_encode(sequence[j - 1]);   // 3' nt of closing
    int sp1 = ViennaUtils::fast_nucleotide_encode(sequence[ci - 1]);  // 5' nt of child
    int sq1 = ViennaUtils::fast_nucleotide_encode(sequence[cj + 1]);  // 3' nt of child
    return viennarna::vrna_E_internal(n1, n2, type1, type2, si1, sj1, sp1, sq1, vp.p);
}

// --------------------------------------------
//            Multibranch Penalty
// --------------------------------------------
int ViennaFunctions::multibranch_penalty(const LoopNode& node, const vrna_md_param& vp) {
    // The closing pair and the children. A pseudoknot counts as a helix.
    const int helices = static_cast<int>(node.children.size()) + 1;
    return vp.p->MLclosing + node.exclusive_unpaired_bases_count * vp.p->MLbase +
           helices * vp.p->MLintern[1];
}

// --------------------------------------------
//        Coaxial Stack with a Mismatch
// --------------------------------------------
int ViennaFunctions::mismatch_on_other_helix_energy(char n5d, char n3d, const vrna_md_param& vp) {
    // Turner 2004, at 37 C
    int energy = -220;
    int enthalpy = -850;
    switch (ViennaUtils::get_pair_type(n5d, n3d, vp.md)) {
        case 1:  // CG
        case 2:  // GC
        case 5:  // AU
        case 6:  // UA
            energy = -250;
            enthalpy = -880;
            break;
        case 3:  // GU
        case 4:  // UG
            energy = -230;
            enthalpy = -860;
            break;
        default: break;
    }
    const double temperature_factor = (vp.md.temperature + 273.15) / 310.15;
    return static_cast<int>(enthalpy - (enthalpy - energy) * temperature_factor);
}

// --------------------------------------------
//              Dangle Energy
// --------------------------------------------

int ViennaFunctions::dangle5_energy(std::size_t i, std::size_t j, const std::string& sequence,
                                    const vrna_md_param& vp, bool is_closing) {
    if (j <= i || j >= sequence.size() || (is_closing ? j == i + 1 : i == 0)) {
        THROW_ERROR("Invalid indices for 5' dangle energy calculation: i = " + std::to_string(i) +
                    ", j = " + std::to_string(j));
    }

    // A closing pair is seen from inside the loop: j.i, with j - 1 on its 5' side.
    const unsigned int type = is_closing
                                  ? ViennaUtils::get_pair_type(sequence[j], sequence[i], vp.md)
                                  : ViennaUtils::get_pair_type(sequence[i], sequence[j], vp.md);
    const int n5d = ViennaUtils::fast_nucleotide_encode(sequence[is_closing ? j - 1 : i - 1]);
    return vp.p->dangle5[type][n5d];
}

int ViennaFunctions::dangle3_energy(std::size_t i, std::size_t j, const std::string& sequence,
                                    const vrna_md_param& vp, bool is_closing) {
    if (j <= i || j >= sequence.size() || (is_closing ? j == i + 1 : j + 1 == sequence.size())) {
        THROW_ERROR("Invalid indices for 3' dangle energy calculation: i = " + std::to_string(i) +
                    ", j = " + std::to_string(j));
    }

    // A closing pair is seen from inside the loop: j.i, with i + 1 on its 3' side.
    const unsigned int type = is_closing
                                  ? ViennaUtils::get_pair_type(sequence[j], sequence[i], vp.md)
                                  : ViennaUtils::get_pair_type(sequence[i], sequence[j], vp.md);
    const int n3d = ViennaUtils::fast_nucleotide_encode(sequence[is_closing ? i + 1 : j + 1]);
    return vp.p->dangle3[type][n3d];
}

// --------------------------------------------
//          Terminal Mismatch Energy
// --------------------------------------------

int ViennaFunctions::mismatch_energy(std::size_t i, std::size_t j, const std::string& sequence,
                                     const vrna_md_param& vp, bool is_external, bool is_closing) {
    if (is_external && is_closing) {
        THROW_ERROR("An external loop has no closing pair to put a mismatch inside of.");
    }
    const bool has_nucleotides = is_closing ? j > i + 2 : (i > 0 && j + 1 < sequence.size());
    if (j <= i || j >= sequence.size() || !has_nucleotides) {
        THROW_ERROR("Invalid indices for mismatch energy calculation: i = " + std::to_string(i) +
                    ", j = " + std::to_string(j));
    }

    // A closing pair is seen from inside the loop: j.i, between j - 1 and i + 1.
    const unsigned int type = is_closing
                                  ? ViennaUtils::get_pair_type(sequence[j], sequence[i], vp.md)
                                  : ViennaUtils::get_pair_type(sequence[i], sequence[j], vp.md);
    const int n5d = ViennaUtils::fast_nucleotide_encode(sequence[is_closing ? j - 1 : i - 1]);
    const int n3d = ViennaUtils::fast_nucleotide_encode(sequence[is_closing ? i + 1 : j + 1]);
    return is_external ? vp.p->mismatchExt[type][n5d][n3d] : vp.p->mismatchM[type][n5d][n3d];
}

// --------------------------------------------
//            Terminal AU Penalty
// --------------------------------------------

int ViennaFunctions::terminal_energy(std::size_t i, std::size_t j, const std::string& sequence,
                                     const vrna_md_param& vp) {
    if (j <= i || j >= sequence.size()) {
        THROW_ERROR("Invalid indices for terminal energy calculation: i = " + std::to_string(i) +
                    ", j = " + std::to_string(j));
    }

    const unsigned int type = ViennaUtils::get_pair_type(sequence[i], sequence[j], vp.md);
    return type > 2 ? vp.p->TerminalAU : 0;
}
}  // namespace knotergy