#pragma once

#include "energy/vienna/ViennaUtils.hpp"
#include "io/parameters/ViennaParams.hpp"
#include "loop_tree/LoopNode.hpp"
#include "preprocessing/RNAEntry.hpp"

#include <algorithm>

namespace knotergy {
/**
 * @brief Provides ViennaRNA-based energy calculation functions for RNA secondary structures.
 *
 * This class wraps ViennaRNA library functions to compute energies for different loop types:
 * stacking pairs, hairpin loops, internal loops, multiloop branches, and external loops.
 * All energy values are returned in centicalories (hundredths of kcal/mol).
 */
class ViennaFunctions {
   public:
    /**
     * @brief Calculate stacking energy for two consecutive base pairs.
     *
     * @param i 5' position of outer base pair.
     * @param j 3' position of outer base pair.
     * @param ci 5' position of inner base pair.
     * @param cj 3' position of inner base pair.
     * @param sequence The RNA nucleotide sequence.
     * @return Stacking energy in centicalories.
     */
    [[nodiscard]] static int stack_energy(std::size_t i, std::size_t j, std::size_t ci,
                                          std::size_t cj, const std::string& sequence,
                                          const vrna_md_param& vp);

    /**
     * @brief Calculate hairpin loop energy.
     *
     * @param i 5' position of closing base pair.
     * @param j 3' position of closing base pair.
     * @param sequence The RNA nucleotide sequence.
     * @param is_inf Whether the energy is infinite (hairpin loop size < 3).
     * @return Hairpin loop energy in centicalories.
     */
    [[nodiscard]] static int hairpin_energy(std::size_t i, std::size_t j,
                                            const std::string& sequence, bool& is_inf,
                                            const vrna_md_param& vp);

    /**
     * @brief Calculate internal loop or bulge energy.
     *
     * @param i 5' position of outer base pair.
     * @param j 3' position of outer base pair.
     * @param ci 5' position of inner base pair.
     * @param cj 3' position of inner base pair.
     * @param sequence The RNA nucleotide sequence.
     * @return Internal loop energy in centicalories.
     */
    [[nodiscard]] static int internal_loop_energy(std::size_t i, std::size_t j, std::size_t ci,
                                                  std::size_t cj, const std::string& sequence,
                                                  const vrna_md_param& vp);

    /**
     * @brief Calculate what a multibranch loop costs without its helix ends and stacking.
     *
     * @param node The loop node representing the multibranch loop.
     * @param vp The ViennaRNA model parameters.
     * @return Penalty in centicalories: one for the loop, one per helix (a pseudoknot counts as a
     * helix) and one per unpaired nucleotide.
     */
    [[nodiscard]] static int multibranch_penalty(const LoopNode& node, const vrna_md_param& vp);

    /**
     * @brief Calculate the second half of a coaxial stack with one nucleotide between the helices.
     *
     * The first half is the mismatch on one of the helices, mismatch_energy(). This is that
     * mismatch stacking on the other helix. It does not depend on the helix, only on whether the
     * mismatch could be a pair. ViennaRNA's files do not have it; these are the values of
     * RNAstructure's coaxstack table.
     *
     * @param n5d The nucleotide on the 5' side of the helix with the mismatch.
     * @param n3d The nucleotide on its 3' side.
     * @param vp The ViennaRNA model parameters.
     * @return Energy in centicalories.
     */
    [[nodiscard]] static int mismatch_on_other_helix_energy(char n5d, char n3d,
                                                            const vrna_md_param& vp);

    /**
     * @brief Calculate the energy of a 5' dangling end on base pair i-j.
     *
     * The dangling nucleotide is i - 1, outside the pair, or j - 1 when the pair closes a
     * multibranch loop (is_closing) and its dangles are inside it.
     *
     * @param i 5' position of the base pair.
     * @param j 3' position of the base pair.
     * @param sequence The RNA nucleotide sequence.
     * @param vp The ViennaRNA model parameters.
     * @param is_closing True when i-j closes a multibranch loop: the dangle is inside the pair.
     * @return Dangle energy in centicalories.
     */
    [[nodiscard]] static int dangle5_energy(std::size_t i, std::size_t j,
                                            const std::string& sequence, const vrna_md_param& vp,
                                            bool is_closing = false);

    /**
     * @brief Calculate the energy of a 3' dangling end on base pair i-j.
     *
     * The dangling nucleotide is j + 1, outside the pair, or i + 1 when the pair closes a
     * multibranch loop (is_closing) and its dangles are inside it.
     *
     * @param i 5' position of the base pair.
     * @param j 3' position of the base pair.
     * @param sequence The RNA nucleotide sequence.
     * @param vp The ViennaRNA model parameters.
     * @param is_closing True when i-j closes a multibranch loop: the dangle is inside the pair.
     * @return Dangle energy in centicalories.
     */
    [[nodiscard]] static int dangle3_energy(std::size_t i, std::size_t j,
                                            const std::string& sequence, const vrna_md_param& vp,
                                            bool is_closing = false);

    /**
     * @brief Calculate the terminal mismatch energy of base pair i-j in an exterior or
     * multibranch loop.
     *
     * The mismatched nucleotides are i - 1 and j + 1, outside the pair, or j - 1 and i + 1 when
     * the pair closes a multibranch loop (is_closing). The terminal AU penalty is not included.
     *
     * @param i 5' position of the base pair.
     * @param j 3' position of the base pair.
     * @param sequence The RNA nucleotide sequence.
     * @param vp The ViennaRNA model parameters.
     * @param is_external True in an exterior loop, false in a multibranch loop.
     * @param is_closing True when i-j closes a multibranch loop: the mismatch is inside the pair.
     * @return Mismatch energy in centicalories.
     */
    [[nodiscard]] static int mismatch_energy(std::size_t i, std::size_t j,
                                             const std::string& sequence, const vrna_md_param& vp,
                                             bool is_external = false, bool is_closing = false);

    /**
     * @brief Calculate the terminal AU penalty of base pair i-j at the end of a helix.
     *
     * @param i 5' position of the base pair.
     * @param j 3' position of the base pair.
     * @param sequence The RNA nucleotide sequence.
     * @param vp The ViennaRNA model parameters.
     * @return The penalty in centicalories; 0 for G-C pairs.
     */
    [[nodiscard]] static int terminal_energy(std::size_t i, std::size_t j,
                                             const std::string& sequence, const vrna_md_param& vp);
};
}  // namespace knotergy