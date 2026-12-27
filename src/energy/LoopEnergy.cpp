#include "energy/LoopEnergy.hpp"

#include "energy/dangles/CoaxialStacking.hpp"
#include "energy/dangles/DangleUtils.hpp"
#include "utils/common.hpp"

#include <algorithm>
#include <string>

namespace knotergy {

namespace {

// One step of the walk through a loop, from 5' to 3'
struct Step {
    enum class Type { Unpaired, Helix, Pseudoknot };

    Type type;
    std::size_t i;
    std::size_t j;
    bool is_closing = false;  // The pair that closes the loop: walked from j to i
};

// Everything a helix can do in its loop. INF: not possible here.
struct StackingOptions {
    int dangle5 = INF;
    int dangle3 = INF;
    int mismatch = INF;
    int coaxial_stack = INF;      // with the helix before it
    int coaxial_mismatch5 = INF;  // with the helix before it, mismatch on that helix
    int coaxial_mismatch3 = INF;  // with the helix before it, mismatch on this helix
};

// The energy functions, for the helices of one loop
class HelixEnergies {
   public:
    HelixEnergies(const EnergyFunctions& functions, const ProcessedRNAEntry& pRNA, bool is_external)
        : functions_(functions),
          sequence_(pRNA.get_sequence()),
          mod_sequence_(pRNA.get_modified_sequence()),
          is_external_(is_external) {}

    int terminal(const Step& h) const {
        return functions_.terminal(h.i, h.j, sequence_, mod_sequence_, h.is_closing);
    }
    int dangle5(const Step& h) const {
        return functions_.d5(h.i, h.j, sequence_, mod_sequence_, h.is_closing);
    }
    int dangle3(const Step& h) const {
        return functions_.d3(h.i, h.j, sequence_, mod_sequence_, h.is_closing);
    }
    int mismatch(const Step& h) const {
        return functions_.mismatch(h.i, h.j, sequence_, mod_sequence_, is_external_, h.is_closing);
    }
    int coaxial_stack(const Step& h, const Step& next) const {
        return functions_.coaxial_stack(first(h), last(h), first(next), last(next), sequence_,
                                        mod_sequence_);
    }
    int coaxial_mismatch(const Step& h, const Step& other) const {
        return functions_.coaxial_mismatch(first(h), last(h), first(other), last(other), sequence_,
                                           mod_sequence_, is_external_);
    }

   private:
    static std::size_t first(const Step& h) { return h.is_closing ? h.j : h.i; }
    static std::size_t last(const Step& h) { return h.is_closing ? h.i : h.j; }

    const EnergyFunctions& functions_;
    const std::string& sequence_;
    const std::vector<std::string_view>& mod_sequence_;
    const bool is_external_;
};

// The children and the unpaired nucleotides between them, from `next` up to `end`
std::vector<Step> walk(const std::vector<LoopNode*>& children, std::size_t next, std::size_t end) {
    std::vector<Step> loop;
    const auto add_unpaired_until = [&](std::size_t position) {
        for (; next < position; ++next) loop.push_back({Step::Type::Unpaired, next, next});
    };

    for (const LoopNode* child : children) {
        if (child->begin < next || child->end <= child->begin || child->end >= end) {
            THROW_ERROR("Invalid child of a loop: begin = " + std::to_string(child->begin) +
                        ", end = " + std::to_string(child->end));
        }
        add_unpaired_until(child->begin);
        const bool is_pseudoknot = child->loop_type == LoopType::Pseudoknot;
        loop.push_back(
            {is_pseudoknot ? Step::Type::Pseudoknot : Step::Type::Helix, child->begin, child->end});
        next = child->end + 1;
    }
    add_unpaired_until(end);
    return loop;
}

// Dangle model 2: both sides of every helix, even if the neighbor is paired or used twice
int both_sides_energy(const std::vector<Step>& loop, std::size_t sequence_size,
                      const HelixEnergies& energies) {
    int energy = 0;
    for (const Step& h : loop) {
        if (h.type != Step::Type::Helix) continue;
        const bool has_n5d = h.is_closing || h.i > 0;
        const bool has_n3d = h.is_closing || h.j + 1 < sequence_size;
        if (has_n5d && has_n3d) {
            energy = add_or_inf(energy, energies.mismatch(h));
        } else if (has_n5d) {
            energy = add_or_inf(energy, energies.dangle5(h));
        } else if (has_n3d) {
            energy = add_or_inf(energy, energies.dangle3(h));
        }
    }
    return energy;
}

// Calculates the lowest energy of a loop. Gets the energy of potentially contributing dangles
// and coaxial stacking. These are filled in "StackingOptions" objects.
std::vector<StackingOptions> find_options(const std::vector<Step>& loop, bool is_circle,
                                          bool coaxial, const HelixEnergies& energies) {
    const std::size_t size = loop.size();
    std::vector<StackingOptions> options(size);

    for (std::size_t k = 0; k < size; ++k) {
        const Step& helix = loop[k];
        if (helix.type != Step::Type::Helix) continue;

        // Check if the n steps before this one matches the type you're looking for.
        // If so, return a pointer to that step. Otherwise, return nullptr.
        // e.g. before(1, Step::Type::Unpaired) returns a pointer to the step before
        // this one if it is unpaired.
        const auto before = [&](std::size_t distance, Step::Type type) -> const Step* {
            if (distance > k && !(is_circle && distance < size)) return nullptr;
            const Step& step = loop[(k + size - distance) % size];
            return step.type == type ? &step : nullptr;
        };
        const bool has_next = k + 1 < size || is_circle;
        const bool unpaired_after = has_next && loop[(k + 1) % size].type == Step::Type::Unpaired;
        const bool unpaired_before = before(1, Step::Type::Unpaired) != nullptr;

        StackingOptions& option = options[k];
        if (unpaired_before) option.dangle5 = energies.dangle5(helix);
        if (unpaired_after) option.dangle3 = energies.dangle3(helix);
        if (unpaired_before && unpaired_after) option.mismatch = energies.mismatch(helix);
        if (!coaxial) continue;

        // Checks if a helix is right before this one, and if so, adds the flush coaxial stacking
        // energy.
        if (const Step* previous = before(1, Step::Type::Helix)) {
            option.coaxial_stack = energies.coaxial_stack(*previous, helix);
        }

        // Checks if a helix has an unpaired nucleotide before it and a helix before that.
        // If so, adds the mismatch mediated coaxial stacking energy.
        const Step* previous = before(2, Step::Type::Helix);
        if (unpaired_before && previous) {
            if (before(3, Step::Type::Unpaired)) {
                option.coaxial_mismatch5 = energies.coaxial_mismatch(*previous, helix);
            }
            if (unpaired_after) {
                option.coaxial_mismatch3 = energies.coaxial_mismatch(helix, *previous);
            }
        }
    }
    return options;
}

// Goes through the loop one step at a time, beginning at step `start` and going around to it. A
// step is one helix or one unpaired nucleotide, and best[n] is the lowest energy of the first n
// steps. Options that are not possible are INF.
int lowest_energy_from(std::size_t start, const std::vector<StackingOptions>& options) {
    const std::size_t size = options.size();
    std::vector<int> best(size + 1, 0);
    for (std::size_t n = 1; n <= size; ++n) {
        best[n] = best[n - 1];  // nothing stacks

        // An option uses up the last `steps` steps: add it to the best energy of the steps before
        const auto use = [&](std::size_t steps, int energy) {
            if (steps <= n && energy < INF) best[n] = std::min(best[n], best[n - steps] + energy);
        };

        // Options that end with this helix. The number is how many steps the option uses up, and
        // the comment lists them.
        const StackingOptions& current = options[(start + n - 1) % size];
        use(2, current.dangle5);            // nucleotide, helix
        use(2, current.coaxial_stack);      // helix, helix
        use(4, current.coaxial_mismatch5);  // nucleotide, helix, nucleotide, helix

        // Options that end with this nucleotide, which is the one after a helix
        if (n < 2) continue;
        const StackingOptions& previous = options[(start + n - 2) % size];
        use(2, previous.dangle3);            // helix, nucleotide
        use(3, previous.mismatch);           // nucleotide, helix, nucleotide
        use(4, previous.coaxial_mismatch3);  // helix, nucleotide, helix, nucleotide
    }
    return best.back();
}

// Dangle models 1 and 4: the best way to stack, using every helix end and every nucleotide at most
// once. With 1, only unpaired nucleotides stack (coaxial = false).
int lowest_stacking_energy(const std::vector<Step>& loop, bool is_circle, bool coaxial,
                           const HelixEnergies& energies) {
    const std::vector<StackingOptions> options = find_options(loop, is_circle, coaxial, energies);

    // An external loop starts at its first step. A multibranch loop is a circle that can start
    // anywhere, but an option is missed if the start (|) splits it. The longest option is 4 steps,
    // so at worst the first 3 starts split it and the 4th does not:
    //   start 0: nucleotide | helix, nucleotide, helix
    //   start 1: nucleotide, helix | nucleotide, helix
    //   start 2: nucleotide, helix, nucleotide | helix
    //   start 3: nucleotide, helix, nucleotide, helix |
    const std::size_t starts = is_circle ? 4 : 1;
    int lowest = 0;
    for (std::size_t start = 0; start < starts; ++start) {
        lowest = std::min(lowest, lowest_energy_from(start, options));
    }
    return lowest;
}

int terminal_energy(const std::vector<Step>& loop, const HelixEnergies& energies) {
    int energy = 0;
    for (const Step& h : loop) {
        if (h.type == Step::Type::Helix) energy = add_or_inf(energy, energies.terminal(h));
    }
    return energy;
}

}  // namespace

int LoopEnergy::external(const std::vector<LoopNode*>& children, const ProcessedRNAEntry& pRNA,
                         DangleModel dangles, const EnergyFunctions& functions) {
    const bool is_circle = false;
    const bool is_external = true;
    const std::size_t sequence_size = pRNA.get_sequence().size();

    const std::vector<Step> loop = walk(children, 0, sequence_size);
    const HelixEnergies energies(functions, pRNA, is_external);
    const int terminal = terminal_energy(loop, energies);

    switch (dangles) {
        case DangleModel::D0: return terminal;
        case DangleModel::D1:
        case DangleModel::D3:  // no coaxial stacking in external loops, like RNAeval
            return add_or_inf(terminal, lowest_stacking_energy(loop, is_circle, false, energies));
        case DangleModel::D2:
            return add_or_inf(terminal, both_sides_energy(loop, sequence_size, energies));
        case DangleModel::D4:
            return add_or_inf(terminal, lowest_stacking_energy(loop, is_circle, true, energies));
    }
    THROW_ERROR("Invalid dangle model: " + std::to_string(static_cast<int>(dangles)));
}

int LoopEnergy::multibranch(const LoopNode& node, const ProcessedRNAEntry& pRNA,
                            DangleModel dangles, const EnergyFunctions& functions) {
    const std::size_t sequence_size = pRNA.get_sequence().size();
    if (node.loop_type != LoopType::Multibranch || node.children.empty() ||
        node.end <= node.begin || node.end >= sequence_size) {
        THROW_ERROR("Not a multibranch loop: begin = " + std::to_string(node.begin) +
                    ", end = " + std::to_string(node.end));
    }

    const int penalty = functions.multibranch_penalty(node);
    if (dangles == DangleModel::D3) {
        // Like RNAeval, without the terminal penalties of the helices
        return add_or_inf(penalty,
                          CoaxialStacking::get_multibranch_dangle_3(node, pRNA, functions));
    }

    const bool is_circle = true;
    const bool is_external = false;
    const bool is_closing = true;

    std::vector<Step> loop = walk(node.children, node.begin + 1, node.end);
    // The loop is a circle, so it does not matter that the closing pair comes last
    loop.push_back({Step::Type::Helix, node.begin, node.end, is_closing});
    const HelixEnergies energies(functions, pRNA, is_external);
    const int helices = add_or_inf(penalty, terminal_energy(loop, energies));

    switch (dangles) {
        case DangleModel::D0: return helices;
        case DangleModel::D1:
            return add_or_inf(helices, lowest_stacking_energy(loop, is_circle, false, energies));
        case DangleModel::D2:
            return add_or_inf(helices, both_sides_energy(loop, sequence_size, energies));
        case DangleModel::D3: break;  // done above
        case DangleModel::D4:
            return add_or_inf(helices, lowest_stacking_energy(loop, is_circle, true, energies));
    }
    THROW_ERROR("Invalid dangle model: " + std::to_string(static_cast<int>(dangles)));
}

}  // namespace knotergy
