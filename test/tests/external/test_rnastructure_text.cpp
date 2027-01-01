// How RNAstructure's loader (external/RNAstructure) reads text: graphemes, numbers and lines.

#include <RNAstructure/detail/text.hpp>
#include <RNAstructure/rnastructure.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <string_view>
#include <vector>

namespace rs = knotergy::rnastructure;

// ============================================================================
// Graphemes
// ============================================================================

TEST(Graphemes, AsciiIsSplitPerByte) {
    const std::vector<std::string_view> g = rs::graphemes::split("ACGU-x");
    ASSERT_EQ(g.size(), 6u);
    EXPECT_EQ(g[0], "A");
    EXPECT_EQ(g[5], "x");
    EXPECT_TRUE(rs::graphemes::is_ascii("ACGU"));
    EXPECT_FALSE(rs::graphemes::is_ascii("ACΨU"));
    EXPECT_EQ(rs::graphemes::first_length("\r\nA"), 2u);
}

TEST(Graphemes, MultiByteSymbols) {
    const std::vector<std::string_view> g =
        rs::graphemes::split("GΨA\xCC\x81\xF0\x9F\x87\xA8\xF0\x9F\x87\xA6U");
    ASSERT_EQ(g.size(), 5u);
    EXPECT_EQ(g[1], "Ψ");
    EXPECT_EQ(g[2], "A\xCC\x81");                         // A + combining acute
    EXPECT_EQ(g[3], "\xF0\x9F\x87\xA8\xF0\x9F\x87\xA6");  // flag (two regional indicators)
    EXPECT_EQ(rs::graphemes::first_length("ΨA"), 2u);
}

// The ASCII shortcut must give the same clusters as segmenting everything with uni-algo.
TEST(Graphemes, MatchesUniAlgoOnRandomText) {
    const std::vector<std::string> pieces = {
        "A",
        "C",
        "G",
        "U",
        "x",
        " ",
        "\t",
        "\r",
        "\n",
        "\r\n",
        "1",
        "#",
        "Ψ",
        "ψ",
        "\xCC\x81",                                      // combining acute accent
        "e\xCC\x88",                                     // e + diaeresis
        "\xF0\x9F\x91\x8D\xF0\x9F\x8F\xBD",              // thumbs up + skin tone
        "\xF0\x9F\x91\xA8\xE2\x80\x8D\xF0\x9F\x91\xA9",  // man ZWJ woman
        "\xE2\x80\x8D",                                  // lone ZWJ
        "\xF0\x9F\x87\xA8",
        "\xF0\x9F\x87\xA6",  // regional indicators
        "\xD8\x80",          // U+0600, a Prepend character
        "\xE1\x84\x80",
        "\xE1\x85\xA1",
        "\xE1\x86\xA8",              // Hangul L, V, T jamo
        "\xEA\xB0\x80",              // Hangul syllable
        "\xEF\xB8\x8F\xE2\x83\xA3",  // VS16 + combining keycap
        "\xCE",
        "\xFF",
        "\x80",                      // ill-formed UTF-8
        "\xE0\xA4\x95\xE0\xA5\x8D",  // Devanagari ka + virama
    };
    std::mt19937 rng(12345);
    std::uniform_int_distribution<std::size_t> piece(0, pieces.size() - 1);
    std::uniform_int_distribution<int> length(0, 24);
    for (int trial = 0; trial < 20000; ++trial) {
        std::string text;
        for (int k = length(rng); k > 0; --k) text += pieces[piece(rng)];
        std::vector<std::string_view> fast;
        std::vector<std::string_view> reference;
        rs::graphemes::split(text, fast);
        rs::graphemes::split_with_uni_algo(text, reference);
        ASSERT_EQ(fast, reference) << "text: " << text;
        if (!text.empty()) {
            ASSERT_EQ(rs::graphemes::first_length(text), reference.front().size());
        }
    }
}

// ============================================================================
// Number parsing (atof / floor_entry_to_short)
// ============================================================================

TEST(Text, ParseDoubleMatchesStrtod) {
    std::vector<std::string> tokens = {".",
                                       "-",
                                       "+",
                                       "+.",
                                       "-.",
                                       "1e",
                                       "1e+",
                                       "1e-3",
                                       "2E2",
                                       "0x10",
                                       "inf",
                                       "-nan",
                                       "abc",
                                       "1.5abc",
                                       ".5",
                                       "5.",
                                       "-0",
                                       "-.0",
                                       "+0.7",
                                       "000012.3400",
                                       "123456789012345678901234",
                                       "0.1000000000000000055511151231257827",
                                       "1e400",
                                       "1.25"};
    std::mt19937 rng(7);
    std::uniform_int_distribution<int> digit(0, 9);
    std::uniform_int_distribution<int> count(0, 6);
    std::uniform_int_distribution<int> coin(0, 3);
    for (int trial = 0; trial < 50000; ++trial) {
        std::string token;
        if (coin(rng) == 0) token += coin(rng) % 2 ? "-" : "+";
        for (int k = count(rng); k > 0; --k) token += char('0' + digit(rng));
        if (coin(rng) != 0) token += '.';
        for (int k = count(rng); k > 0; --k) token += char('0' + digit(rng));
        if (coin(rng) == 0) token += "e" + std::to_string(digit(rng) - 5);
        tokens.push_back(token);
    }
    for (const std::string& token : tokens) {
        const double expected = std::strtod(token.c_str(), nullptr);
        const double got = rs::detail::parse_double(token);
        if (std::isnan(expected)) {
            EXPECT_TRUE(std::isnan(got)) << token;
        } else if (expected == 0.0 && got == 0.0 &&
                   token.substr(0, token.find_first_of("eE")).find_first_of("0123456789") ==
                       std::string::npos) {
            // No number at all, such as "-." or "-.e1": zero, whose sign is the C library's
            // choice (negative from MinGW's strtod, positive from the others and from
            // parse_double).
        } else {
            EXPECT_EQ(std::memcmp(&expected, &got, sizeof got), 0) << token << " " << expected;
        }
    }
}

TEST(Text, EntryToEnergyMatchesRNAstructure) {
    // RNAstructure: (short)floor(atof(x) * conversionfactor + .5), "." is INFINITE_ENERGY.
    auto reference = [](const std::string& token) -> rs::Energy {
        if (token == ".") return rs::kInfiniteEnergy;
        return static_cast<rs::Energy>(std::floor(std::atof(token.c_str()) * 10 + .5));
    };
    std::vector<std::string> tokens = {".",    "-.0",   "0.45",    "0.15",  "-1.25",
                                       "3.42", "-0.05", "1.079",   "+0.7",  "2.",
                                       "-",    "",      "12345.6", "9999.9"};
    std::mt19937 rng(11);
    std::uniform_int_distribution<int> value(-50000, 50000);
    std::uniform_int_distribution<int> decimals(0, 3);
    for (int trial = 0; trial < 50000; ++trial) {
        const int places = decimals(rng);
        char buffer[64];
        std::snprintf(buffer, sizeof buffer, "%.*f", places, value(rng) / std::pow(10.0, places));
        tokens.emplace_back(buffer);
    }
    for (const std::string& token : tokens) {
        if (std::fabs(std::atof(token.c_str())) > 3000) continue;  // outside short in tenths
        EXPECT_EQ(rs::detail::entry_to_energy(token), reference(token)) << token;
    }
}

TEST(Text, DataLinesFollowReadDatatableLines) {
    const auto lines = rs::detail::data_lines("\xEF\xBB\xBF# c\n  \n\t A  X \r\n#x\nlast");
    ASSERT_EQ(lines.size(), 2u);
    EXPECT_EQ(lines[0].text, "A  X");
    EXPECT_EQ(lines[0].number, 3u);
    EXPECT_EQ(lines[1].text, "last");
}
