#pragma once

// Files and folders for the tests, the same on every platform.
//
// Paths are UTF-8 std::strings, which is what external/RNAstructure takes (on Windows as well,
// where a plain char path would be read in the system's code page). Folder names such as "m1Ψ" are
// part of the tests, so every access goes through std::filesystem::u8path().

#include <gtest/gtest.h>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <random>
#include <string>
#include <system_error>
#include <vector>

namespace knotergy_test {

inline void write_text(const std::string& path, const std::string& text) {
    std::ofstream file(std::filesystem::u8path(path), std::ios::binary);
    ASSERT_TRUE(file.is_open()) << path;
    file.write(text.data(), static_cast<std::streamsize>(text.size()));
}

inline std::string file_text(const std::string& path) {
    std::ifstream file(std::filesystem::u8path(path), std::ios::binary);
    EXPECT_TRUE(file.is_open()) << path;
    return std::string(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>());
}

inline void make_dir(const std::string& path) {
    EXPECT_TRUE(std::filesystem::create_directory(std::filesystem::u8path(path))) << path;
}

// Temporary folders of this test program, removed when it exits.
struct TempDirs {
    std::vector<std::string> paths;
    TempDirs() = default;
    TempDirs(const TempDirs&) = delete;
    TempDirs& operator=(const TempDirs&) = delete;
    ~TempDirs() {
        for (const std::string& path : paths) {
            std::error_code ignored;
            std::filesystem::remove_all(std::filesystem::u8path(path), ignored);
        }
    }
};

inline std::string make_temp_dir() {
    static TempDirs dirs;
    static std::mt19937_64 random{std::random_device{}()};
    const std::filesystem::path parent = std::filesystem::temp_directory_path();
    for (int attempt = 0; attempt < 100; ++attempt) {
        const std::filesystem::path dir = parent / ("knotergy_test_" + std::to_string(random()));
        std::error_code error;
        if (std::filesystem::create_directory(dir, error)) {
            dirs.paths.push_back(dir.u8string());
            return dirs.paths.back();
        }
    }
    ADD_FAILURE() << "cannot make a temporary folder in " << parent.u8string();
    return std::string();
}

// Names of the entries of @p dir that start with @p prefix, sorted.
inline std::vector<std::string> files_with_prefix(const std::string& dir,
                                                  const std::string& prefix) {
    std::vector<std::string> names;
    std::error_code error;
    for (std::filesystem::directory_iterator entry(std::filesystem::u8path(dir), error), end;
         !error && entry != end; entry.increment(error)) {
        const std::string name = entry->path().filename().u8string();
        if (name.compare(0, prefix.size(), prefix) == 0) names.push_back(name);
    }
    std::sort(names.begin(), names.end());
    return names;
}

}  // namespace knotergy_test
