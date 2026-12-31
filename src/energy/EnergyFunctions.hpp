#pragma once
#include "io/parameters/AllParams.hpp"
#include "io/parameters/ModParams.hpp"
#include "io/parameters/PseudoknotParams.hpp"
#include "io/parameters/RNAstructureParams.hpp"
#include "io/parameters/ViennaParams.hpp"
#include "loop_tree/LoopNode.hpp"
#include "preprocessing/ProcessedRNAEntry.hpp"

namespace knotergy {

enum class DangleModel;

/// Adds two energies. INF, a loop that the parameters do not allow, stays INF.
[[nodiscard]] inline constexpr int add_or_inf(int a, int b) {
    if (a >= INF || b >= INF) {
        return INF;
    }
    return a + b;
}

class EnergyFunctions {
   public:
    EnergyFunctions(const AllParams& params)
        : params_(params),
          vp_(params.vp_),
          rsp_(params.rsp_),
          pkp_(params.pkp_),
          mp_(params.mp_),
          em_(params.pk_free_energy_model_),
          pk_em_(params.pk_energy_model_) {}

    [[nodiscard]] int stack(const std::size_t i, const std::size_t j, const std::size_t ci,
                            const std::size_t cj, const std::string& sequence,
                            const std::vector<std::string_view>& mod_sequence) const;
    [[nodiscard]] int d5(const std::size_t i, const std::size_t j, const std::string& sequence,
                         const std::vector<std::string_view>& mod_sequence,
                         const bool is_closing = false) const;
    [[nodiscard]] int d3(const std::size_t i, const std::size_t j, const std::string& sequence,
                         const std::vector<std::string_view>& mod_sequence,
                         const bool is_closing = false) const;
    [[nodiscard]] int mismatch(const std::size_t i, const std::size_t j,
                               const std::string& sequence,
                               const std::vector<std::string_view>& mod_sequence,
                               const bool is_external = false, const bool is_closing = false) const;
    [[nodiscard]] int terminal(const std::size_t i, const std::size_t j,
                               const std::string& sequence,
                               const std::vector<std::string_view>& mod_sequence,
                               const bool is_closing = false) const;
    [[nodiscard]] int hairpin(const std::size_t i, const std::size_t j, const std::string& sequence,
                              const std::vector<std::string_view>& mod_sequence,
                              bool& is_inf) const;
    [[nodiscard]] int internal(const std::size_t i, const std::size_t j, const std::size_t ci,
                               const std::size_t cj, const std::string& sequence,
                               const std::vector<std::string_view>& mod_sequence) const;

    /**
     * @brief Coaxial stack of two helices of a loop with nothing between them.
     *
     * The pairs are given as the loop meets them from 5' to 3': i-j for a branch of the loop, and
     * j-i for the pair that closes it. next_i comes right after j.
     */
    [[nodiscard]] int coaxial_stack(const std::size_t i, const std::size_t j,
                                    const std::size_t next_i, const std::size_t next_j,
                                    const std::string& sequence,
                                    const std::vector<std::string_view>& mod_sequence) const;

    /**
     * @brief Coaxial stack of two helices with one nucleotide between them.
     *
     * That nucleotide and the one on the other side of i-j form a mismatch on i-j, which also
     * stacks on the other helix. The pairs are given as in coaxial_stack(), and the other helix can
     * be on either side of i-j.
     */
    [[nodiscard]] int coaxial_mismatch(const std::size_t i, const std::size_t j,
                                       const std::size_t other_i, const std::size_t other_j,
                                       const std::string& sequence,
                                       const std::vector<std::string_view>& mod_sequence,
                                       const bool is_external = false) const;

    /// What a multibranch loop costs without its helix ends and stacking. With enf2Simple, efn2
    /// --simple's penalty.
    [[nodiscard]] int multibranch_penalty(const LoopNode& node) const;

    /// The whole loop with the dangle model of the parameters: LoopEnergy with -d, or with full
    /// coaxial stacking for RNAstructure's parameters.
    [[nodiscard]] int multibranch(const LoopNode& node, const ProcessedRNAEntry& pRNA) const;
    [[nodiscard]] int external(const std::vector<LoopNode*>& children,
                               const ProcessedRNAEntry& pRNA) const;

   private:
    [[nodiscard]] bool uses_rnastructure() const;
    [[nodiscard]] DangleModel dangle_model() const;

    [[maybe_unused]] const AllParams& params_;
    const vrna_md_param& vp_;
    const rnastructure_param& rsp_;
    [[maybe_unused]] const pk_param& pkp_;
    const all_mod_params& mp_;
    const PKFreeEnergyModel em_;
    [[maybe_unused]] const PKEnergyModel pk_em_;
};
}  // namespace knotergy
