#include "utils/WindowsConsole.hpp"

#ifdef _WIN32

#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>

// after windows.h
#include <shellapi.h>

#include <cstddef>
#include <cstdio>
#include <iostream>

namespace knotergy {

namespace {

std::string to_utf8(const wchar_t* text) {
    const int size = WideCharToMultiByte(CP_UTF8, 0, text, -1, nullptr, 0, nullptr, nullptr);
    if (size <= 1) return "";
    std::string utf8(static_cast<std::size_t>(size), '\0');
    WideCharToMultiByte(CP_UTF8, 0, text, -1, utf8.data(), size, nullptr, nullptr);
    utf8.pop_back();  // size counts the terminating zero
    return utf8;
}

}  // namespace

WindowsConsole::WindowsConsole(int& argc, char**& argv) {
    int count = 0;
    wchar_t** wide = CommandLineToArgvW(GetCommandLineW(), &count);
    if (wide != nullptr) {
        for (int i = 0; i < count; ++i) arguments_.push_back(to_utf8(wide[i]));
        LocalFree(wide);

        for (std::string& argument : arguments_) argv_.push_back(argument.data());
        argv_.push_back(nullptr);
        argc = count;
        argv = argv_.data();
    }

    code_page_ = GetConsoleOutputCP();
    if (code_page_ != 0) SetConsoleOutputCP(CP_UTF8);

    for (const DWORD stream : {STD_OUTPUT_HANDLE, STD_ERROR_HANDLE}) {
        const HANDLE handle = GetStdHandle(stream);
        DWORD mode = 0;
        if (!GetConsoleMode(handle, &mode)) continue;  // a file or a pipe
        if ((mode & ENABLE_VIRTUAL_TERMINAL_PROCESSING) != 0) continue;
        if (SetConsoleMode(handle, mode | ENABLE_VIRTUAL_TERMINAL_PROCESSING)) {
            changed_modes_.push_back({handle, mode});
        }
    }
}

WindowsConsole::~WindowsConsole() {
    std::cout.flush();
    std::fflush(stdout);

    for (const Mode& mode : changed_modes_) SetConsoleMode(mode.handle, mode.value);
    if (code_page_ != 0) SetConsoleOutputCP(code_page_);
}

}  // namespace knotergy

#endif
