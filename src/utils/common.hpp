#pragma once

#include "io/output/colors.hpp"

#include <sys/stat.h>

#include <dirent.h>

#include <atomic>
#include <cerrno>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <limits>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace knotergy {

/**
 * @brief Format a message together with the function, file and line it came from.
 *
 * Used for detailed errors (DetailedException::detailed_message()) and detailed warnings
 * (print_warning()), so that both look the same.
 *
 * @param title Heading of the message, e.g. "❌ ERROR".
 * @param message The message itself.
 * @param file Source file the message came from.
 * @param line Line number the message came from.
 * @param func Function the message came from.
 */
[[nodiscard]] inline std::string format_detailed_message(const char* title,
                                                         const std::string& message,
                                                         const char* file, int line,
                                                         const char* func) {
    std::ostringstream oss;

    oss << "\n"
        << "══════════════════════════════════════\n"
        << title << '\n'
        << "══════════════════════════════════════\n"
        << message << "\n\n"
        << "📍 Location:\n"
        << "  Function : " << func << '\n'
        << "  File     : " << file << '\n'
        << "  Line     : " << line << '\n'
        << "══════════════════════════════════════";

    return oss.str();
}

/**
 * @brief Custom exception class with both short and detailed error messages.
 *
 * what() returns only the short user-facing message.
 * detailed_message() returns the full debug message with file, line, and function.
 */
class DetailedException : public std::runtime_error {
   public:
    /**
     * @brief Construct a detailed exception.
     *
     * @param message Error message.
     * @param file Source file where error occurred.
     * @param line Line number where error occurred.
     * @param func Function name where error occurred.
     */
    DetailedException(const std::string& message, const char* file, int line, const char* func)
        : std::runtime_error(message),
          message_(message),
          file_(file),
          line_(line),
          func_(func),
          detailed_message_(format_detailed_message("❌ ERROR", message, file, line, func)) {}

    /**
     * @brief Return the short user-facing error message.
     */
    [[nodiscard]] const std::string& message() const noexcept { return message_; }

    /**
     * @brief Return the full detailed debug message.
     */
    [[nodiscard]] const std::string& detailed_message() const noexcept { return detailed_message_; }

    /**
     * @brief Return source file where the exception was thrown.
     */
    [[nodiscard]] const std::string& file() const noexcept { return file_; }

    /**
     * @brief Return line number where the exception was thrown.
     */
    [[nodiscard]] int line() const noexcept { return line_; }

    /**
     * @brief Return function where the exception was thrown.
     */
    [[nodiscard]] const std::string& function() const noexcept { return func_; }

   private:
    std::string message_;
    std::string file_;
    int line_;
    std::string func_;
    std::string detailed_message_;
};

/// Macro to throw a DetailedException with current file, line, and function.
#define THROW_ERROR(msg) throw ::knotergy::DetailedException((msg), __FILE__, __LINE__, __func__)

/**
 * @brief The switch behind set_detailed_warnings(). Off by default.
 */
[[nodiscard]] inline std::atomic<bool>& detailed_warnings_flag() noexcept {
    static std::atomic<bool> enabled{false};
    return enabled;
}

/**
 * @brief Make warnings print the function, file and line they came from.
 *
 * main() turns this on for -v/--verbose, the same flag that makes errors print
 * DetailedException::detailed_message() instead of the short message.
 */
inline void set_detailed_warnings(bool enabled) noexcept {
    detailed_warnings_flag().store(enabled, std::memory_order_relaxed);
}

/**
 * @brief Print a warning to stderr and carry on. Call it through WARNING.
 *
 * Prints "[WARNING] message", or, once set_detailed_warnings(true) has been called, the message
 * with the function, file and line it came from, laid out like a detailed error. Each warning is
 * written in one piece, so warnings from parallel jobs do not interleave.
 *
 * @param message Warning message, without a trailing newline.
 * @param file Source file the warning came from.
 * @param line Line number the warning came from.
 * @param func Function the warning came from.
 */
inline void print_warning(const std::string& message, const char* file, int line,
                          const char* func) {
    const std::string text =
        detailed_warnings_flag().load(std::memory_order_relaxed)
            ? format_detailed_message("⚠️ WARNING", message, file, line, func) + '\n'
            : WARNING + message + '\n';

    static std::mutex output_mutex;
    const std::lock_guard<std::mutex> lock(output_mutex);
    std::cerr << text;
}

/// Macro to print a warning with current file, line, and function. Unlike THROW_ERROR, execution
/// continues.
#define PRINT_WARNING(msg) ::knotergy::print_warning((msg), __FILE__, __LINE__, __func__)

/// Maximum value of std::size_t, used as a sentinel for "no index" or "invalid index".
constexpr std::size_t NULL_INDEX = static_cast<std::size_t>(-1);
constexpr int NULL_ENERGY = std::numeric_limits<int>::max();

/**
 * @brief Trims leading and trailing whitespace from a string.
 *
 * This function modifies the input string in-place to remove any leading
 * and trailing whitespace characters, including spaces, tabs, newlines,
 * carriage returns, form feeds, vertical tabs, and quotes.
 *
 * @param s The string to be trimmed.
 */
inline void trim(std::string& s) {
    const char* ws = " \t\n\r\f\v\"";

    // Trim left
    std::size_t start = s.find_first_not_of(ws);
    if (start == std::string::npos) {
        s.clear();
        return;
    }

    // Trim right
    std::size_t end = s.find_last_not_of(ws);

    s = s.substr(start, end - start + 1);
}

}  // namespace knotergy