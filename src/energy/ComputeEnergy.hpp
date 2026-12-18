#pragma once
#include "energy/EnergyFunctions.hpp"
#include "energy/pseudoknots/DirksPierce2009.hpp"
#include "io/output/EnergyBreakdown.hpp"
#include "io/parameters/AllParams.hpp"
#include "loop_tree/LoopNode.hpp"
#include "preprocessing/ProcessedRNAEntry.hpp"
#include "preprocessing/RNAProcessor.hpp"

namespace knotergy {
/**
 * @brief Computes the total energy of an RNA secondary structure including pseudoknots.
 *
 * This class processes a loop tree representation of an RNA structure and calculates
 * the Gibbs free energy contribution of each loop. It uses ViennaRNA or RNAstructure for
 * non-pseudoknotted loops (EnergyFunctions) and specialized pseudoknot energy functions for
 * pseudoknotted loops.
 */
class ComputeEnergy {
   public:
    /**
     * @brief Construct a ComputeEnergy object and process the loop tree.
     *
     * Upon construction, this immediately processes the entire loop tree starting
     * from the root node and calculates the total energy.
     *
     * @param root_node Raw pointer to the root node of the loop tree.
     * @param processed_rna The processed RNA entry containing sequence and structure information.
     * @param params The energy parameters and which energy model to use.
     * @param pk_dangles Whether to include pseudoknot dangle energy contributions (default: false).
     * @param efn2_correction Whether to apply the efn2 single-bulge correction (default: false).
     * @param verbose Whether to print detailed energy breakdown (default: false).
     */
    ComputeEnergy(LoopNode& root_node, const ProcessedRNAEntry& processed_rna,
                  const AllParams& params, bool pk_dangles = false, bool efn2_correction = false,
                  VerbosityLevel verbose = VerbosityLevel::Quiet)
        : root_node_{root_node},
          pRNA_{processed_rna},
          params_{params},
          functions_{params},
          sequence_{processed_rna.get_sequence()},
          mod_sequence_{processed_rna.get_modified_sequence()},
          pk_dangles_{pk_dangles},
          efn2_correction_{efn2_correction} {
        if ((pk_dangles || efn2_correction) &&
            params.pk_free_energy_model_ != PKFreeEnergyModel::ViennaRNA2) {
            THROW_ERROR("--pk-dangles and --efn2-correction only work with ViennaRNA parameters.");
        }
        process_tree(root_node_, verbose);
    };

    /**
     * @brief Get the total computed energy of the RNA structure.
     *
     * @return The total Gibbs free energy in centicalories (hundredths of kcal/mol).
     */
    [[nodiscard]] double getEnergy() const { return energy_; };
    [[nodiscard]] bool getInfiniteEnergyFlag() const { return infinite_energy_flag_; };

   private:
    LoopNode& root_node_;
    const ProcessedRNAEntry& pRNA_;
    const AllParams& params_;
    EnergyFunctions functions_;
    const std::string& sequence_;
    const std::vector<std::string_view>& mod_sequence_;
    double energy_ = 0.0;
    bool infinite_energy_flag_ = false;  ///< True if any loop produces infinite energy
    bool pk_dangles_ = false;            ///< Include pseudoknot dangle energy contributions
    bool efn2_correction_ = false;       ///< Flag for efn2 single-bulge correction

    /**
     * @brief Process the entire loop tree and calculate energies.
     *
     * Recursively traverses the loop tree and computes energy for each node.
     *
     * @param root_node The root node of the loop tree to process.
     * @param verbosity The level of verbosity for the energy breakdown (default: Quiet).
     */
    void process_tree(LoopNode& root_node, VerbosityLevel verbosity = VerbosityLevel::Quiet);

    /**
     * @brief Process a single loop node and compute its energy contribution.
     *
     * @param node The loop node to process.
     * @return The energy contribution of this node in centicalories.
     */
    double process_node(LoopNode& node);
};

}  // namespace knotergy