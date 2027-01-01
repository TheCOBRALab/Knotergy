#include "FileUtils.hpp"

#include "utils/common.hpp"

#include <RNAstructure/detail/files.hpp>
#include <sys/stat.h>

#include <sstream>
#include <stack>

#ifdef _WIN32
#include <exception>
#include <filesystem>
#include <system_error>
#endif

namespace knotergy {

namespace {

// These two are the same for the parameter loader in external/RNAstructure, which has them for
// Windows too.
using rnastructure::detail::directory_entries;
using rnastructure::detail::environment_variable;

enum class PathType { Missing, File, Directory, Other };

#ifdef _WIN32

namespace fs = std::filesystem;

// Conda packages for Windows have in Library/ what the others have at the top of the environment.
constexpr const char* kCondaDataFolder = "Library/share/knotergy";

// Windows' own functions take wide strings. Text that is not UTF-8 is the path of nothing.
fs::path native_path(const std::string& path) {
    try {
        return fs::u8path(path);
    } catch (const std::exception&) {
        return fs::path();
    }
}

PathType path_type(const std::string& path) {
    std::error_code error;
    const fs::file_status status = fs::status(native_path(path), error);
    if (!fs::exists(status)) return PathType::Missing;
    if (fs::is_regular_file(status)) return PathType::File;
    return fs::is_directory(status) ? PathType::Directory : PathType::Other;
}

bool make_directory(const std::string& path) {
    std::error_code error;
    return fs::create_directory(native_path(path), error);
}

std::uint64_t modification_time(const std::string& path) {
    struct _stat64 info = {};
    if (_wstat64(native_path(path).c_str(), &info) != 0) return 0;
    return static_cast<std::uint64_t>(info.st_mtime);
}

#else

constexpr const char* kCondaDataFolder = "share/knotergy";

const std::string& native_path(const std::string& path) { return path; }

// filesystem::exists not supported in older macOS Conda packages
PathType path_type(const std::string& path) {
    struct stat info = {};
    if (::stat(path.c_str(), &info) != 0) return PathType::Missing;
    if (S_ISREG(info.st_mode)) return PathType::File;
    return S_ISDIR(info.st_mode) ? PathType::Directory : PathType::Other;
}

bool make_directory(const std::string& path) { return ::mkdir(path.c_str(), 0755) == 0; }

std::uint64_t modification_time(const std::string& path) {
    struct stat info = {};
    if (::stat(path.c_str(), &info) != 0) return 0;
    return static_cast<std::uint64_t>(info.st_mtime);
}

#endif

}  // namespace

// Mostly used for resolving default data paths
std::string FileUtils::resolve_data_path(const std::string& path, bool check_exists) {
    // Conda package path
    const std::string conda_prefix = environment_variable("CONDA_PREFIX");
    const bool running_in_conda = !conda_prefix.empty();
    const std::string conda_path = join_path(join_path(conda_prefix, kCondaDataFolder), path);
    if (running_in_conda) {
        if (!check_exists || file_exists(conda_path)) {
            return conda_path;
        }
    }

    // Source-tree path (Knotergy is the root)
    std::string source_path = join_path(std::string(KNOTERGY_SOURCE_DIR), path);
    if (!check_exists || file_exists(source_path)) {
        return source_path;
    }

    // Explicit/direct path first (Likely won't be used, but just in case)
    if (!check_exists || file_exists(path)) {
        return path;
    }

    std::ostringstream msg;

    msg << "Data file not found: " << source_path;

    // Only mention Conda when actually running inside an activated Conda env
    if (running_in_conda) {
        msg << ". Checked conda path: " << conda_path;
    }

    // THROW_ERROR(msg.str());
    PRINT_WARNING(msg.str());
    return "";
}

// checks if the a slash should be added between base and path, and returns the joined path
std::string FileUtils::join_path(const std::string& base, const std::string& path) {
    if (base.empty()) return path;
    if (path.empty()) return base;

    if (base.back() == '/' || base.back() == '\\') {
        return base + path;
    }

    return base + "/" + path;
}

bool FileUtils::file_exists(const std::string& name) {
    return path_type(name) != PathType::Missing;
}

// Check if path is a file
bool FileUtils::is_file(const std::string& name) { return path_type(name) == PathType::File; }

// Check if path is a directory
bool FileUtils::is_directory(const std::string& name) {
    return path_type(name) == PathType::Directory;
}

bool FileUtils::create_directory(const std::string& path) { return make_directory(path); }

std::ifstream FileUtils::open_input(const std::string& path, std::ios::openmode mode) {
    return std::ifstream(native_path(path), mode | std::ios::in);
}

std::ofstream FileUtils::open_output(const std::string& path, std::ios::openmode mode) {
    return std::ofstream(native_path(path), mode | std::ios::out | std::ios::trunc);
}

// Get file modification time as uint64_t timestamp, or 0 if file doesn't exist or on error
std::uint64_t FileUtils::get_file_mtime(const std::string& path) {
    return path.empty() ? 0 : modification_time(path);
}

// List files in a directory
std::vector<std::string> FileUtils::get_files_in_dir(const std::string& dir, bool include_dirs,
                                                     bool recursive) {
    std::vector<std::string> out;

    std::stack<std::string> dirs_to_process;
    dirs_to_process.push(dir);

    while (!dirs_to_process.empty()) {
        std::string current_dir = dirs_to_process.top();
        dirs_to_process.pop();

        std::vector<std::string> names;
        if (!directory_entries(current_dir, names)) {
            THROW_ERROR("Unable to read the folder: " + current_dir);
        }

        for (const std::string& name : names) {
            const std::string full_path = join_path(current_dir, name);

            // add to list if it's a file
            if (is_file(full_path) || (include_dirs && is_directory(full_path)))
                out.push_back(full_path);
            if (recursive && is_directory(full_path)) dirs_to_process.push(full_path);
        }
    }

    return out;
}

// Helper to extract filename without extension from a path
std::string FileUtils::strip_extension(const std::string& path) {
    // 1. Extract filename
    std::size_t slash = path.find_last_of("/\\");
    std::string filename = (slash == std::string::npos) ? path : path.substr(slash + 1);

    // 2. Handle hidden files like ".bashrc"
    if (!filename.empty() && filename[0] == '.') {
        std::size_t dot = filename.find('.', 1);  // skip first dot
        if (dot == std::string::npos) {
            return filename;  // no extension
        }
    }

    // 3. Remove extension
    std::size_t dot = filename.find_last_of('.');
    if (dot != std::string::npos) {
        filename = filename.substr(0, dot);
    }

    return filename;
}

bool FileUtils::has_vienna_header(const std::string& path) {
    std::ifstream in = open_input(path);
    std::string line;
    std::getline(in, line);
    return line.rfind("## RNAfold parameter file", 0) == 0;
}

}  // namespace knotergy