#include "energy/rnastructure/RNAstructureFunctions.hpp"

#include <RNAstructure/eval/hairpin.hpp>
#include <RNAstructure/eval/internal.hpp>
#include <RNAstructure/eval/multibranch.hpp>
#include <RNAstructure/eval/stacking.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <numeric>

namespace knotergy {

namespace {

// efn2's penalty(a, b), in RNAstructure's units (tenths of kcal/mol).
int raw_helix_end(std::size_t a, std::size_t b, const std::string& sequence,
                  const std::vector<std::string_view>& mod_sequence,
                  const rnastructure_param& rsp) {
    const rnastructure::Datatable& d = rsp.data;
    const auto code = [&](std::size_t k) {
        return RNAstructureUtils::rnastructure_code(k, sequence, mod_sequence, rsp);
    };
    if (b >= 1 && a + 1 < sequence.size()) {
        return d.helix_ends(code(a), code(b), code(a + 1), code(b - 1));
    }
    return d.helix_ends(code(b), code(a), code(b + 1), code(a - 1));  // at an end of the sequence
}

// The last index of RNAstructure's dangle table: which side of the helix the nucleotide is on.
constexpr std::size_t kDangle3 = 1;
constexpr std::size_t kDangle5 = 2;

// efn2's erg4. The table has the pair as the loop sees it: first the nucleotide whose 3'
// neighbor is in the loop (the 3' dangle), then the one whose 5' neighbor is (the 5' dangle).
// For a branch of the loop that is j then i; for the pair that closes it, i then j.
int dangle_energy(std::size_t i, std::size_t j, std::size_t side, bool is_closing,
                  const std::string& sequence, const std::vector<std::string_view>& mod_sequence,
                  const rnastructure_param& rsp) {
    const bool has_nucleotide =
        is_closing ? j > i + 1 : (side == kDangle5 ? i > 0 : j + 1 < sequence.size());
    if (j <= i || j >= sequence.size() || !has_nucleotide) {
        THROW_ERROR(std::string("Invalid indices for ") + (side == kDangle5 ? "5'" : "3'") +
                    " dangle energy calculation: i = " + std::to_string(i) +
                    ", j = " + std::to_string(j) +
                    (is_closing ? ", dangle inside the pair" : ", dangle outside the pair"));
    }

    const rnastructure::Datatable& d = rsp.data;
    const auto code = [&](std::size_t k) {
        return RNAstructureUtils::rnastructure_code(k, sequence, mod_sequence, rsp);
    };
    const std::size_t first = is_closing ? i : j;
    const std::size_t second = is_closing ? j : i;
    const std::size_t dangling = side == kDangle3 ? first + 1 : second - 1;
    return RNAstructureUtils::from_rnastructure(
        d.dangle(code(first), code(second), code(dangling), side));
}

}  // namespace

// --------------------------------------------
//               Stack Energy
// --------------------------------------------
int RNAstructureFunctions::stack_energy(std::size_t i, std::size_t j, std::size_t ci,
                                        std::size_t cj, const std::string& sequence,
                                        const std::vector<std::string_view>& mod_sequence,
                                        const rnastructure_param& rsp) {
    const rnastructure::Datatable& d = rsp.data;
    rnastructure::Code l_code =
        RNAstructureUtils::rnastructure_code(i, sequence, mod_sequence, rsp);
    rnastructure::Code r_code =
        RNAstructureUtils::rnastructure_code(j, sequence, mod_sequence, rsp);
    rnastructure::Code cl_code =
        RNAstructureUtils::rnastructure_code(ci, sequence, mod_sequence, rsp);
    rnastructure::Code cr_code =
        RNAstructureUtils::rnastructure_code(cj, sequence, mod_sequence, rsp);

    return RNAstructureUtils::from_rnastructure(d.stack(l_code, r_code, cl_code, cr_code));
}

// --------------------------------------------
//               Helix End
// --------------------------------------------
int RNAstructureFunctions::helix_end(std::size_t a, std::size_t b, const std::string& sequence,
                                     const std::vector<std::string_view>& mod_sequence,
                                     const rnastructure_param& rsp) {
    return RNAstructureUtils::from_rnastructure(raw_helix_end(a, b, sequence, mod_sequence, rsp));
}

// --------------------------------------------
//             Hairpin Energy
// --------------------------------------------
int RNAstructureFunctions::hairpin_energy(std::size_t i, std::size_t j, const std::string& sequence,
                                          const std::vector<std::string_view>& mod_sequence,
                                          const rnastructure_param& rsp, bool& is_inf) {
    if (j <= i || j >= sequence.size()) {
        THROW_ERROR("Invalid indices for hairpin energy calculation: i = " + std::to_string(i) +
                    ", j = " + std::to_string(j));
    }

    // loop size
    const std::size_t size = j - i - 1;

    if (size < 3) {
        PRINT_WARNING("Hairpin loop size is too small (usually < 3). Infinite Energy. Pairing: " +
                      std::string(1, sequence[i]) + "-" + std::string(1, sequence[j]) +
                      " i: " + std::to_string(i + 1) + ", j: " + std::to_string(j + 1));
        is_inf = true;
        return INF;
    }

    const auto code = [&](std::size_t k) {
        return RNAstructureUtils::rnastructure_code(k, sequence, mod_sequence, rsp);
    };
    const rnastructure::Code none = rnastructure::kNoNucleotide;

    // The loop from i to j: special hairpins are looked up by the whole loop, and a loop of
    // nothing but C has a penalty.
    std::vector<rnastructure::Code> loop(size + 2);
    for (std::size_t k = 0; k < loop.size(); ++k) loop[k] = code(i + k);
    // The nucleotides outside the closing pair that efn2 looks at, where the sequence has
    // them: i - 1 and j + 1 for the helix end, i - 1 and i - 2 for the GGG-U closure bonus.
    const rnastructure::Code n5d_outer = i >= 1 ? code(i - 1) : none;
    const rnastructure::Code n5d_outer2 = i >= 2 ? code(i - 2) : none;
    const rnastructure::Code n3d_outer = j + 1 < sequence.size() ? code(j + 1) : none;

    // A closing pair RNAstructure does not allow or a forbidden table entry (N beside a closing
    // helix of one pair, for example) makes the hairpin infinite.
    const int energy = RNAstructureUtils::from_rnastructure(rnastructure::hairpin_energy(
        size, loop.data(), n5d_outer, n5d_outer2, n3d_outer, rsp.data));
    if (energy == INF) is_inf = true;
    return energy;
}

// --------------------------------------------
//            Internal Loop Energy
// --------------------------------------------
int RNAstructureFunctions::internal_loop_energy(std::size_t i, std::size_t j, std::size_t ci,
                                                std::size_t cj, const std::string& sequence,
                                                const std::vector<std::string_view>& mod_sequence,
                                                const rnastructure_param& rsp) {
    // c = child or nested bp
    if (j <= i || cj <= ci || ci <= i || j <= cj || j >= sequence.size()) {
        THROW_ERROR("Invalid indices for internal loop energy calculation: i = " +
                    std::to_string(i) + ", j = " + std::to_string(j) +
                    ", ci = " + std::to_string(ci) + ", cj = " + std::to_string(cj));
    }

    const std::size_t n1 = ci - i - 1;  // unpaired bases 5' side
    const std::size_t n2 = j - cj - 1;  // unpaired bases 3' side
    if (n1 + n2 == 0) return stack_energy(i, j, ci, cj, sequence, mod_sequence, rsp);

    const auto code = [&](std::size_t k) {
        return RNAstructureUtils::rnastructure_code(k, sequence, mod_sequence, rsp);
    };
    const rnastructure::Code none = rnastructure::kNoNucleotide;

    // A single bulged nucleotide can sit at any of the identical nucleotides next to it, paired
    // or not: count the positions, 5' of the bulge and 3' of it.
    std::size_t bulge_run = 1;
    if (n1 + n2 == 1) {
        const std::size_t bulge = n1 == 1 ? i + 1 : j - 1;
        const rnastructure::Code bulged = code(bulge);
        for (std::size_t k = bulge; k > 0 && code(k - 1) == bulged; --k) ++bulge_run;
        for (std::size_t k = bulge + 1; k < sequence.size() && code(k) == bulged; ++k) ++bulge_run;
    }

    // The closing pair and the child pair
    const rnastructure::Code i_code = code(i);
    const rnastructure::Code j_code = code(j);
    const rnastructure::Code ci_code = code(ci);
    const rnastructure::Code cj_code = code(cj);

    // The dangling nucleotides outside the closing pair
    // n5d_outer is the nucleotide 5' on the outer side of the closing pair,
    // n3d_inner is the nucleotide 3' dangle on the inner side of the closing pair, etc.
    const rnastructure::Code n5d_outer = i >= 1 ? code(i - 1) : none;
    const rnastructure::Code n3d_inner = code(i + 1);
    const rnastructure::Code n5d_inner = code(j - 1);
    const rnastructure::Code n3d_outer = j + 1 < sequence.size() ? code(j + 1) : none;

    // The dangling nucleotides of the child pair
    const rnastructure::Code c_n5d_outer = code(ci - 1);
    const rnastructure::Code c_n3d_inner = code(ci + 1);
    const rnastructure::Code c_n5d_inner = code(cj - 1);
    const rnastructure::Code c_n3d_outer = code(cj + 1);

    return RNAstructureUtils::from_rnastructure(rnastructure::internal_loop_energy(
        n1, n2, i_code, j_code, ci_code, cj_code, n3d_inner, n5d_inner, c_n5d_outer, c_n3d_outer,
        n5d_outer, n3d_outer, c_n3d_inner, c_n5d_inner, bulge_run, rsp.data));
}

// --------------------------------------------
//              Dangle Energy
// --------------------------------------------
int RNAstructureFunctions::dangle5_energy(std::size_t i, std::size_t j, const std::string& sequence,
                                          const std::vector<std::string_view>& mod_sequence,
                                          const rnastructure_param& rsp, bool is_closing) {
    return dangle_energy(i, j, kDangle5, is_closing, sequence, mod_sequence, rsp);
}

int RNAstructureFunctions::dangle3_energy(std::size_t i, std::size_t j, const std::string& sequence,
                                          const std::vector<std::string_view>& mod_sequence,
                                          const rnastructure_param& rsp, bool is_closing) {
    return dangle_energy(i, j, kDangle3, is_closing, sequence, mod_sequence, rsp);
}

// --------------------------------------------
//          Terminal Mismatch Energy
// --------------------------------------------
int RNAstructureFunctions::mismatch_energy(std::size_t i, std::size_t j,
                                           const std::string& sequence,
                                           const std::vector<std::string_view>& mod_sequence,
                                           const rnastructure_param& rsp, bool is_external,
                                           bool is_closing) {
    if (is_external && is_closing) {
        THROW_ERROR("An external loop has no closing pair to put a mismatch inside of.");
    }
    const bool has_nucleotides = is_closing ? j > i + 2 : (i > 0 && j + 1 < sequence.size());
    if (j <= i || j >= sequence.size() || !has_nucleotides) {
        THROW_ERROR("Invalid indices for mismatch energy calculation: i = " + std::to_string(i) +
                    ", j = " + std::to_string(j) +
                    (is_closing ? ", mismatch inside the pair" : ", mismatch outside the pair"));
    }

    const rnastructure::Datatable& d = rsp.data;
    const auto code = [&](std::size_t k) {
        return RNAstructureUtils::rnastructure_code(k, sequence, mod_sequence, rsp);
    };
    // The pair as the loop sees it, as for the dangles: then its 3' and its 5' dangle.
    const std::size_t first = is_closing ? i : j;
    const std::size_t second = is_closing ? j : i;
    const rnastructure::Code n3d = code(first + 1);
    const rnastructure::Code n5d = code(second - 1);
    const rnastructure::Table4D table =
        is_external ? rnastructure::Table4D::Tstack : rnastructure::Table4D::Tstkm;
    return RNAstructureUtils::from_rnastructure(
        d.table4(table, code(first), code(second), n3d, n5d));
}

// --------------------------------------------
//               Coaxial Stacks
// --------------------------------------------
int RNAstructureFunctions::coaxial_stack_energy(std::size_t i, std::size_t j, std::size_t next_i,
                                                std::size_t next_j, const std::string& sequence,
                                                const std::vector<std::string_view>& mod_sequence,
                                                const rnastructure_param& rsp) {
    const auto code = [&](std::size_t k) {
        return RNAstructureUtils::rnastructure_code(k, sequence, mod_sequence, rsp);
    };
    const rnastructure::Code i_code = code(i);
    const rnastructure::Code j_code = code(j);
    const rnastructure::Code next_i_code = code(next_i);
    const rnastructure::Code next_j_code = code(next_j);

    return RNAstructureUtils::from_rnastructure(
        rnastructure::coaxial_stack_energy(i_code, j_code, next_i_code, next_j_code, rsp.data));
}

int RNAstructureFunctions::coaxial_mismatch_energy(
    std::size_t i, std::size_t j, std::size_t other_i, std::size_t other_j,
    const std::string& sequence, const std::vector<std::string_view>& mod_sequence,
    const rnastructure_param& rsp) {
    const auto code = [&](std::size_t k) {
        return RNAstructureUtils::rnastructure_code(k, sequence, mod_sequence, rsp);
    };
    const rnastructure::Code i_code = code(i);
    const rnastructure::Code j_code = code(j);
    const rnastructure::Code other_i_code = code(other_i);
    const rnastructure::Code other_j_code = code(other_j);
    const rnastructure::Code n5d = code(i - 1);
    const rnastructure::Code n3d = code(j + 1);

    // RNAstructure/eval has a function for the other helix after i-j and one for the one before it.
    // They are the same lookup, from the point of view of the helix with the mismatch.
    return RNAstructureUtils::from_rnastructure(rnastructure::coaxial_stack_mismatch5_energy(
        i_code, j_code, other_i_code, other_j_code, n5d, n3d, rsp.data));
}

// --------------------------------------------
//            Multibranch Penalty
// --------------------------------------------
int RNAstructureFunctions::multibranch_penalty(const LoopNode& node, const rnastructure_param& rsp,
                                               rnastructure::MultibranchRule rule) {
    const rnastructure::MiscLoop& m = rsp.data.misc();

    // Unpaired nucleotides after each helix. The first helix is the closing pair.
    std::vector<int> gaps;
    std::size_t next = node.begin + 1;
    for (const LoopNode* child : node.children) {
        gaps.push_back(static_cast<int>(child->begin - next));
        next = child->end + 1;
    }
    gaps.push_back(static_cast<int>(node.end - next));

    const int helices = static_cast<int>(gaps.size());
    const int unpaired = std::accumulate(gaps.begin(), gaps.end(), 0);
    const int penalty = m.efn2a + helices * m.efn2c;
    if (rule == rnastructure::MultibranchRule::Simple) {
        return RNAstructureUtils::from_rnastructure(penalty + unpaired * m.efn2b);
    }

    // Beyond 8 unpaired nucleotides, efn2 switches to a logarithm (1.1 kcal/mol, not a parameter)
    int unpaired_penalty = unpaired * m.efn2b;
    if (unpaired > 8) {
        unpaired_penalty = 8 * m.efn2b + static_cast<int>(11.0 * std::log(unpaired / 8.0) + 0.5);
    }

    const int strain = helices % 2 != 0 && unpaired <= 1 ? m.strain : 0;

    // How much the gaps on the two sides of a helix differ, on average, and at most 2. In single
    // precision like efn2, so that it rounds the same way.
    int differences = 0;
    for (std::size_t k = 0; k < gaps.size(); ++k) {
        differences += std::abs(gaps[k] - gaps[(k + 1) % gaps.size()]);
    }
    const float average = static_cast<float>(differences) / static_cast<float>(helices);
    const float asymmetry = static_cast<float>(m.mlasym) * std::min(2.0F, average);

    return RNAstructureUtils::from_rnastructure(penalty + unpaired_penalty + strain +
                                                static_cast<int>(asymmetry + 0.5));
}

}  // namespace knotergy
