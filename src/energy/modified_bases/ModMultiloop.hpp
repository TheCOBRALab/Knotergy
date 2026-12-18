#pragma once
#include "energy/modified_bases/ModBaseUtils.hpp"

namespace knotergy {
class ModMultiloop {
   public:
    [[nodiscard]] static int find_mod_multiloop_energy(const LoopNode& node,
                                                       const ProcessedRNAEntry& pRNA,
                                                       const vrna_md_param& vp,
                                                       const all_mod_params& mp);
};
}  // namespace knotergy
