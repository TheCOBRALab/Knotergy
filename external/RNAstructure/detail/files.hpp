#pragma once

/**
 * @file RNAstructure/detail/files.hpp
 * @brief The loader's access to the file system: the one place that differs between platforms.
 *
 * A path is a std::string with '/' between folders. Linux and macOS take it as it is. On
 * Windows it is UTF-8 and '\\' separates folders as well. The C library of Windows reads a char
 * path in the system's code page, and not every code page has the "Ψ" of a folder such as
 * "m1Ψ" (the Western European one has none), so there these functions convert the path and
 * call the wide-character functions.
 */

#include <cstdio>
#include <string>
#include <string_view>
#include <vector>

namespace knotergy::rnastructure::detail {

/// The characters that separate the folders of a path, for find_last_of() and the like.
#ifdef _WIN32
inline constexpr char kPathSeparators[] = "/\\";
#else
inline constexpr char kPathSeparators[] = "/";
#endif

/// True when @p c separates the folders of a path.
[[nodiscard]] constexpr bool is_path_separator(char c) noexcept {
    return std::string_view(kPathSeparators).find(c) != std::string_view::npos;
}

/// fopen(@p path, "rb"); a null pointer when the file cannot be opened.
[[nodiscard]] std::FILE* open_for_reading(const std::string& path);

/// True when @p path is an existing directory.
[[nodiscard]] bool directory_exists(const std::string& path);

/// Appends the names of the entries of @p directory to @p names, in no particular order and
/// without "." and "..". Returns false when the directory cannot be read.
[[nodiscard]] bool directory_entries(const std::string& directory, std::vector<std::string>& names);

/// The value of the environment variable @p name; empty when it is not set.
[[nodiscard]] std::string environment_variable(const char* name);

}  // namespace knotergy::rnastructure::detail
