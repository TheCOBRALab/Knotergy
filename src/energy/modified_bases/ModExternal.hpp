#pragma once
#include "energy/modified_bases/ModBaseUtils.hpp"

namespace knotergy {
class ModExternal {
   public:
    [[nodiscard]] static int find_mod_external_energy(const std::vector<LoopNode*>& children,
                                                      const ProcessedRNAEntry& pRNA,
                                                      const vrna_md_param& vp,
                                                      const all_mod_params& mp);
};
}  // namespace knotergy
