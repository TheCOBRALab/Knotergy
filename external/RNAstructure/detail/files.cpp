#include "RNAstructure/detail/files.hpp"

#ifdef _WIN32
// Windows has no POSIX directory functions. std::filesystem converts UTF-8 to the wide strings
// that the system's own functions take.
#include <cstdlib>
#include <cstring>
#include <exception>
#include <filesystem>
#include <system_error>
#else
// POSIX directory access (std::filesystem is avoided for older macOS toolchains, as in
// Knotergy).
#include <sys/stat.h>

#include <dirent.h>

#include <cstdlib>
#endif

namespace knotergy::rnastructure::detail {

#ifdef _WIN32

namespace {
namespace fs = std::filesystem;
}  // namespace

// u8path() and u8string() throw for text that is not valid UTF-8 or UTF-16. Such a path names
// nothing that could be opened, and such a file name is none of a parameter set's.

std::FILE* open_for_reading(const std::string& path) {
    try {
        return _wfopen(fs::u8path(path).c_str(), L"rb");
    } catch (const std::exception&) {
        return nullptr;
    }
}

bool directory_exists(const std::string& path) {
    if (path.empty()) return false;
    try {
        std::error_code error;
        return fs::is_directory(fs::u8path(path), error);
    } catch (const std::exception&) {
        return false;
    }
}

bool directory_entries(const std::string& directory, std::vector<std::string>& names) {
    try {
        std::error_code error;
        fs::directory_iterator entry(fs::u8path(directory), error);
        for (; !error && entry != fs::directory_iterator(); entry.increment(error)) {
            try {
                names.push_back(entry->path().filename().u8string());
            } catch (const std::exception&) {}
        }
        return !error;
    } catch (const std::exception&) {
        return false;
    }
}

std::string environment_variable(const char* name) {
    const std::wstring wide_name(name, name + std::strlen(name));  // names are ASCII
    const wchar_t* value = _wgetenv(wide_name.c_str());
    if (value == nullptr) return std::string();
    try {
        return fs::path(value).u8string();
    } catch (const std::exception&) {
        return std::string();
    }
}

#else

std::FILE* open_for_reading(const std::string& path) { return std::fopen(path.c_str(), "rb"); }

bool directory_exists(const std::string& path) {
    struct stat info {};
    return !path.empty() && ::stat(path.c_str(), &info) == 0 && S_ISDIR(info.st_mode);
}

bool directory_entries(const std::string& directory, std::vector<std::string>& names) {
    DIR* dir = ::opendir(directory.c_str());
    if (dir == nullptr) return false;
    while (const dirent* entry = ::readdir(dir)) {
        const std::string name = entry->d_name;
        if (name != "." && name != "..") names.push_back(name);
    }
    ::closedir(dir);
    return true;
}

std::string environment_variable(const char* name) {
    const char* value = std::getenv(name);
    return value == nullptr ? std::string() : std::string(value);
}

#endif

}  // namespace knotergy::rnastructure::detail
