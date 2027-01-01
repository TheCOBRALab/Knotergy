#pragma once

namespace knotergy {

/// What stacks on the ends of the helices of a loop (-d)
enum class DangleModel {
    D0 = 0,  // Nothing
    D1 = 1,  // Unpaired nucleotides, each one used once
    D2 = 2,  // The nucleotides on both sides of every helix, always
    D3 = 3,  // RNAeval's -d 3: D1, and flush coaxial stacking in multibranch loops
    D4 = 4,  // Full coaxial stacking: flush and mismatch-mediated, as in RNAstructure
};

}  // namespace knotergy
