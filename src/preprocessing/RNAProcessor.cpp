#include "RNAProcessor.hpp"

#include <string>

namespace knotergy {
ProcessedRNAEntry RNAProcessor::process_rna(RNAEntry rna, const all_mod_params& modified_params,
                                            Convert convert) {
    if (rna.structure.empty()) {
        PRINT_WARNING("RNA structure for " + rna.name +
                      " is empty. Using process_rna_sequence_only() instead.");
        return process_rna_sequence_only(rna, modified_params, convert);
    }

    bool has_modified_bases = false;
    std::string unmodified_sequence;
    std::vector<std::string_view> mod_sequence;
    std::string& raw_sequence = rna.sequence;
    std::string& structure = rna.structure;

    convert_sequence(rna, convert);

    // Helper lambda to validate that the sequence length matches the structure length
    auto validate_sequence_structure_length = [&](std::size_t sequence_length) {
        if (sequence_length != rna.structure.size()) {
            THROW_ERROR("Sequence length does not match Structure length\nSequence length: " +
                        std::to_string(sequence_length) +
                        "\nStructure length: " + std::to_string(rna.structure.size()));
        }
    };

    // Modified bases present
    if (!modified_params.empty()) {
        mod_sequence = ProcessedRNAEntry::parse_modified_sequence(raw_sequence, structure);
        validate_sequence_structure_length(mod_sequence.size());
        unmodified_sequence = compute_unmodified_sequence(mod_sequence, modified_params, rna.size(),
                                                          has_modified_bases);
    }

    // No modified bases present
    else {
        // Check for invalid bases in the input sequence
        for (char base : rna.sequence) {
            if (!is_unmodified_base(base)) {
                THROW_ERROR("Sequence contains invalid base: '" + std::string(1, base) + "'");
                break;
            }
        }

        validate_sequence_structure_length(rna.sequence.size());
        unmodified_sequence = rna.sequence;
    }

    std::vector<std::size_t> pair_table =
        compute_pair_table(rna, unmodified_sequence, mod_sequence);
    std::vector<int> unpaired_prefix_sum = compute_unpaired_counts(pair_table);
    std::size_t number_of_pairs =
        (rna.size() - static_cast<std::size_t>(unpaired_prefix_sum.back())) / 2;
    std::vector<ClosedRegion> closed_regions = compute_closed_regions(pair_table, number_of_pairs);

    return ProcessedRNAEntry{std::move(rna),
                             std::move(unmodified_sequence),
                             std::move(pair_table),
                             std::move(closed_regions),
                             std::move(unpaired_prefix_sum),
                             has_modified_bases};
};

ProcessedRNAEntry RNAProcessor::process_rna_sequence_only(RNAEntry rna,
                                                          const all_mod_params& modified_params,
                                                          Convert convert) {
    bool has_modified_bases = false;
    std::string unmodified_sequence;
    std::vector<std::string_view> mod_sequence;
    std::string& raw_sequence = rna.sequence;

    convert_sequence(rna, convert);

    // Modified bases present
    if (!modified_params.empty()) {
        mod_sequence = ProcessedRNAEntry::parse_modified_sequence(raw_sequence);
        unmodified_sequence = compute_unmodified_sequence(mod_sequence, modified_params, rna.size(),
                                                          has_modified_bases);
    }

    // No modified bases present
    else {
        // Check for invalid bases in the input sequence
        for (char base : rna.sequence) {
            if (!is_unmodified_base(base)) {
                THROW_ERROR("Sequence contains invalid base: '" + std::string(1, base) + "'");
                break;
            }
        }

        unmodified_sequence = rna.sequence;
    }

    return ProcessedRNAEntry{std::move(rna), std::move(unmodified_sequence), has_modified_bases};
};

void RNAProcessor::convert_sequence(RNAEntry& rna, Convert convert) {
    if (convert == Convert::TtoU) {
        for (char& base : rna.sequence) {
            if (base == 'T') base = 'U';
        }
    } else if (convert == Convert::UtoT) {
        for (char& base : rna.sequence) {
            if (base == 'U') base = 'T';
        }
    }
}

// ([...)] = 5, 6, -1, -1, -1, 0, 1
std::vector<std::size_t> RNAProcessor::compute_pair_table(
    const std::string& structure, const std::string& unmodified_sequence,
    const std::vector<std::string_view>& mod_sequence) {
    constexpr unsigned char MAX_CHAR = 128;
    constexpr unsigned char INVALID_CHAR = '\0';

    // Lookup tables for bracket matching. Indexed by ASCII character code.
    std::array<char, MAX_CHAR> open_to_close{};  // open('(') -> close(')')
    std::array<char, MAX_CHAR> close_to_open{};  // close(')') -> open('(')

    // Adds valid bracket pairs to the lookup tables
    auto add_bracket = [&](char open, char close) {
        open_to_close[static_cast<unsigned char>(open)] = close;
        close_to_open[static_cast<unsigned char>(close)] = open;
    };

    add_bracket('(', ')');
    add_bracket('[', ']');
    add_bracket('{', '}');
    add_bracket('<', '>');

    // Adds A-Z and a-z as valid brackets. e.g. open('A') -> close('a')
    for (char c = 'A'; c <= 'Z'; ++c) {
        add_bracket(c, static_cast<char>(std::tolower(c)));
    }

    const std::size_t n = structure.size();

    // Messages count from 1, like the energy breakdown (-v).

    // sequence and mod_sequence are optional inputs
    // If provided, it will check for valid base pairs, and warn for invalid pairs.
    const bool check_pairs = !unmodified_sequence.empty();
    const bool have_mod_seq = !mod_sequence.empty();

    // Initialize all pair_table to NULL_INDEX (unpaired).
    std::vector<std::size_t> pair_table(n, NULL_INDEX);

    // Stacks for each type of opening bracket. Indexed by ASCII character code.
    std::array<std::vector<std::size_t>, MAX_CHAR> stacks;

    for (std::size_t i = 0; i < n; ++i) {
        const unsigned char c = static_cast<unsigned char>(structure[i]);

        // Skip unpaired bases
        if (c == '.') {
            continue;
        }
        // If it's an opening bracket, push its index onto the corresponding stack
        if (c < MAX_CHAR && open_to_close[c] != INVALID_CHAR) {
            stacks[c].push_back(i);
            continue;
        }

        // If it's a closing bracket, pop from the corresponding opening stack and record the pair
        if (c < MAX_CHAR && close_to_open[c] != INVALID_CHAR) {
            const unsigned char open = static_cast<unsigned char>(close_to_open[c]);
            auto& stack = stacks[open];

            if (stack.empty()) {
                THROW_ERROR("Invalid RNA structure: bracket '" + std::string(1, structure[i]) +
                            "' at index " + std::to_string(i + 1) + " was never opened");
            }

            // get's the index of the opening bracket
            const std::size_t j = stack.back();
            stack.pop_back();

            // record the pairing
            pair_table[i] = j;
            pair_table[j] = i;

            // Validate pair_table if sequence information is available
            if (check_pairs && !can_pair(unmodified_sequence[j], unmodified_sequence[i])) {
                // Name the bases as the user wrote them, modified ones included
                auto base_at = [&](std::size_t k) {
                    return have_mod_seq ? std::string(mod_sequence[k])
                                        : std::string(1, unmodified_sequence[k]);
                };
                PRINT_WARNING("Base pair '" + base_at(j) + "' can't pair with '" + base_at(i) +
                              "' at indices " + std::to_string(j + 1) + ", " +
                              std::to_string(i + 1));
            }

            continue;
        }

        // If we reach here, the character is invalid (not a dot or a recognized bracket)
        THROW_ERROR("Invalid RNA structure: invalid character '" + std::string(1, structure[i]) +
                    "' at index " + std::to_string(i + 1));
    }

    // After processing, all stacks should be empty if the structure is well-formed
    for (std::size_t c = 0; c < MAX_CHAR; ++c) {
        if (!stacks[c].empty()) {
            THROW_ERROR("Invalid RNA structure: opening bracket '" +
                        std::string(1, static_cast<char>(c)) + "' at index " +
                        std::to_string(stacks[c].back() + 1) + " was not closed");
        }
    }

    return pair_table;
}

// ([...)] = 5, 6, -1, -1, -1, 0, 1
std::vector<std::size_t> RNAProcessor::compute_pair_table(
    const RNAEntry& rna, const std::string& unmodified_sequence,
    const std::vector<std::string_view>& mod_sequence) {
    return compute_pair_table(rna.structure, unmodified_sequence, mod_sequence);
}

// Computes all closed regions from a pairing list using an interval-merging stack algorithm.
// Assumes properly balanced pair_table.
// Traverses from right to left to ensure it's sorted by start index without needing an explicit
// sort step.
std::vector<ClosedRegion> RNAProcessor::compute_closed_regions(
    const std::vector<std::size_t>& pair_table, std::size_t number_of_pairs) {
    // Initialization and preallocation
    std::vector<ClosedRegion> closed_regions;
    std::vector<ClosedRegion> stack;
    closed_regions.reserve(number_of_pairs);
    stack.reserve(std::min(number_of_pairs, std::size_t{32}));  // rough estimate of stack depth

    // Traverse the pair_table from right to left
    for (std::size_t idx = pair_table.size(); idx-- > 0;) {
        std::size_t paired_idx = pair_table[idx];
        if (paired_idx == NULL_INDEX) continue;  // Skip unpaired bases

        // Closing base: e.g. ")" or "]".
        if (idx > paired_idx) {
            stack.emplace_back(paired_idx, idx);
            continue;
        }

        // Opening base: e.g. "(" or "[".

        // Merging pairs extends the left boundary (Hence smallest_left)
        // Popping from stack extends the right boundary
        const ClosedRegion current_pair(idx, paired_idx);
        std::size_t smallest_left = current_pair.begin;

        // Merge any nested regions whose end lies within [idx, current_pair.end)
        while (!stack.empty() && (stack.back().end < current_pair.end)) {
            smallest_left = std::min(smallest_left, stack.back().begin);
            stack.pop_back();
        }

        if (stack.empty()) THROW_ERROR("Unbalanced pair_table\n");

        // Extend region if any nested intervals were merged.
        stack.back().begin = std::min(smallest_left, stack.back().begin);

        // If this opening base starts the region, move it to result.
        if (current_pair.begin == stack.back().begin) {
            closed_regions.push_back(stack.back());
            stack.pop_back();
        }
    }

    // Because we scanned right-to-left, completed regions were appended in descending begin order.
    // Reverse is linear, not sorting.
    std::reverse(closed_regions.begin(), closed_regions.end());
    return closed_regions;
}

// prefix sum
// ([...)] = 0, 0, 0, 1, 2, 3, 3, 3
std::vector<int> RNAProcessor::compute_unpaired_counts(const std::vector<std::size_t>& pair_table) {
    int count = 0;
    std::size_t n = pair_table.size();
    std::vector<int> unpaired_prefix_sum;

    unpaired_prefix_sum.assign(n + 1, 0);
    for (std::size_t i = 0; i < n; ++i) {
        count += (pair_table[i] == NULL_INDEX);
        unpaired_prefix_sum[i + 1] = count;
    }
    return unpaired_prefix_sum;
};

// 6AAUUP -> AAAUUU
std::string RNAProcessor::compute_unmodified_sequence(
    const std::vector<std::string_view>& modified_sequence_views, const all_mod_params& mp,
    const std::size_t rna_length, bool& has_modified_bases) {
    std::string unmodified_sequence;
    unmodified_sequence.reserve(rna_length);

    bool has_modified_bases_local = false;

    // Convert modified sequence to unmodified sequence
    for (const std::string_view& mod_base : modified_sequence_views) {
        if (mod_base.empty()) {
            THROW_ERROR(
                "A string view in the modified sequence is empty. This should never happen.");
        }

        // If it's an unmodified base, just append it
        if (is_unmodified_base(mod_base)) {
            unmodified_sequence.append(mod_base);
            continue;
        }

        has_modified_bases_local = true;

        // If it's a modified base, convert to unmodified using parameters
        const std::string* unmod_base_ptr = mp.get_unmodified_base(std::string(mod_base));

        // lookup modified -> unmodified
        if (unmod_base_ptr != nullptr) {
            unmodified_sequence += *unmod_base_ptr;
        } else {
            THROW_ERROR("Base '" + std::string(mod_base) + "' at index " +
                        std::to_string(unmodified_sequence.size() + 1) +
                        " is not a valid base (not found in modified params and is not a standard "
                        "unmodified base)");
        }
    }

    has_modified_bases = has_modified_bases_local;
    return unmodified_sequence;
}

// Check if a base is unmodified
bool RNAProcessor::is_unmodified_base(const std::string_view& b) {
    if (b.size() != 1)
        return false;  // Multi-character "base" are considered modified (e.g. ❤️‍🩹)
    return is_unmodified_base(static_cast<unsigned char>(b[0])) == true;
}

bool RNAProcessor::is_unmodified_base(char b) {
    return is_unmodified_base(static_cast<unsigned char>(b)) == true;
}

bool RNAProcessor::has_unmodified_base(const std::vector<std::string>& symbols) {
    for (const std::string& symbol : symbols) {
        if (is_unmodified_base(symbol)) return true;
    }
    return false;
}

}  // namespace knotergy