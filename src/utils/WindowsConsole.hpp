#pragma once

#ifdef _WIN32

#include <string>
#include <vector>

namespace knotergy {

/**
 * @brief What main() needs on Windows before it reads its arguments or prints anything.
 *
 * Everything in Knotergy is UTF-8: file names, symbols such as Ψ, and what it prints ("37°C").
 * Windows gives main() the arguments in the system's code page and shows the output in the
 * console's. Neither is UTF-8 on most computers. So for as long as this object exists,
 * - argc and argv are the command line in UTF-8,
 * - the console reads UTF-8, and shows colours instead of their codes ("←[32m").
 *
 * The console belongs to the shell as well, so the destructor gives it back as it was.
 */
class WindowsConsole {
   public:
    WindowsConsole(int& argc, char**& argv);
    ~WindowsConsole();

    WindowsConsole(const WindowsConsole&) = delete;
    WindowsConsole& operator=(const WindowsConsole&) = delete;

   private:
    // windows.h is only for the .cpp: it has a macro ERROR, as colors.hpp does.
    struct Mode {
        void* handle;
        unsigned long value;
    };

    std::vector<std::string> arguments_;
    std::vector<char*> argv_;
    unsigned int code_page_ = 0;       // before it was changed; 0: there is no console
    std::vector<Mode> changed_modes_;  // as they were, in the order they were changed
};

}  // namespace knotergy

#endif
