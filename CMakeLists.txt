cmake_minimum_required(VERSION 3.15)

project(Knotergy
    VERSION 0.4.1
    LANGUAGES CXX
    DESCRIPTION "Knotergy: A C++ library for computing energy values of pseudoknotted structures"
)


# Set the C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)


# Knotergy is either the project that is being built, or a dependency of it (FetchContent or
# add_subdirectory). CMAKE_SOURCE_DIR is the folder of the project that is being built, so
# Knotergy's own files are found from CMAKE_CURRENT_SOURCE_DIR.
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    set(KNOTERGY_IS_TOP_LEVEL ON)
else()
    set(KNOTERGY_IS_TOP_LEVEL OFF)
endif()

# Define a global compile definition for the source directory,
# so it can be used in both the library and tests
add_compile_definitions(
    KNOTERGY_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
)

# ------------------------- External Dependencies -------------------------
include(FetchContent)

message(STATUS "Fetching external dependencies... this may take a while on the first run")

# Helper for visible dependency progress
function(fetch_dependency NAME)
    message(STATUS "")
    message(STATUS "============================================================")
    message(STATUS "Fetching dependency: ${NAME}")
    message(STATUS "============================================================")

    FetchContent_MakeAvailable(${NAME})

    message(STATUS "Loaded dependency: ${NAME}")
endfunction()


# ----------------- nlohmann/json -----------------
set(JSON_Install OFF CACHE BOOL "" FORCE)

FetchContent_Declare(nlohmann_json
    GIT_REPOSITORY https://github.com/nlohmann/json.git
    GIT_TAG        v3.12.0
)

fetch_dependency(nlohmann_json)


# ----------------- uni-algo -----------------
set(UNI_ALGO_HEADER_ONLY ON CACHE BOOL "" FORCE)

FetchContent_Declare(uni_algo
    GIT_REPOSITORY https://github.com/uni-algo/uni-algo.git
    GIT_TAG        v1.2.0
)

fetch_dependency(uni_algo)


message(STATUS "")
message(STATUS "All external dependencies loaded successfully.")

# ------------------------- Configurations -------------------------

# Default build type if none is specified
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

# -------------------------------------------------------------------
#                             C++ Flags
# -------------------------------------------------------------------

if(MSVC)
    # Visual Studio's compiler. CMake has its flags for Debug and Release, and with Visual Studio's
    # project files the choice between the two is made when building (--config Release). It has no
    # configuration Strict: -DCMAKE_BUILD_TYPE=Strict makes warnings errors, whatever is built.
    # These are for the library and the program, not for the tests and GoogleTest.
    set(KNOTERGY_MSVC_WARNINGS /W4)
    if(CMAKE_BUILD_TYPE STREQUAL "Strict")
        list(APPEND KNOTERGY_MSVC_WARNINGS /WX)
    endif()

# Debug configuration
elseif(CMAKE_BUILD_TYPE STREQUAL "Debug" OR CMAKE_BUILD_TYPE STREQUAL "Strict")
    message(STATUS "Building in Debug mode")
    add_compile_options(
        -g
        -O0
        -Wall
        -Wextra
        -Wpedantic
        -Wshadow
        -Wsign-compare
        -Wconversion
        -Wsign-conversion
        -fno-omit-frame-pointer
    )

    if(CMAKE_BUILD_TYPE STREQUAL "Strict")
        add_compile_options(-Werror)
    endif()

    # GCC for Windows (MinGW) has no sanitizers
    if(NOT WIN32)
        add_compile_options(-fsanitize=address,undefined -fno-sanitize-recover=all)
        add_link_options(-fsanitize=address,undefined -fno-sanitize-recover=all)
    endif()
else()
    # Normal (Release or other non-Debug builds)
    message(STATUS "Building in Release/Normal mode")
    add_compile_options(
        -O3
        -Wall
        -Wextra
        -Wpedantic
    )
endif()

# No fused multiply-add, for the files where rounding has to be the same on every platform (Clang
# fuses by default on Apple Silicon)
if(NOT MSVC)
    set(KNOTERGY_NO_FMA -ffp-contract=off)
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    set(KNOTERGY_NO_FMA /clang:-ffp-contract=off)
else()
    set(KNOTERGY_NO_FMA /fp:precise)
endif()


# -------------------------------------------------------------------
#                      GoogleTest Configuration
# -------------------------------------------------------------------
option(BUILD_TESTING "Build unit tests" ON)

if(NOT KNOTERGY_IS_TOP_LEVEL)
    # The tests are for Knotergy's own build, not for a project that uses it.
elseif (NOT BUILD_TESTING)
    message(STATUS "Unit tests are disabled. To enable them, set -DBUILD_TESTING=ON")
elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/test/googletest/CMakeLists.txt")
    enable_testing()
    # Visual Studio: the same C++ runtime as Knotergy, or the tests do not link
    set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
    add_subdirectory(test)
    add_subdirectory(test/googletest)
else()
    message(WARNING "
============================================================
 GoogleTest submodule not found. Unit tests will be disabled.
------------------------------------------------------------
To enable unit testing, please do one of the following:

  1. If you already cloned the repository:
     Run the following command to initialize submodules:
         git submodule update --init --recursive

  2. If you haven't cloned the repository yet:
     Clone it with submodules using:
         git clone --recursive <repo-url>

After initializing the submodule, re-run CMake to enable tests.
============================================================")
endif()

# -------------------------------------------------------------------
#                     Knotergy Configuration
# -------------------------------------------------------------------

# ------------------------- Source Files -------------------------
file(GLOB_RECURSE KnotergySources
    ${CMAKE_CURRENT_SOURCE_DIR}/src/io/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/preprocessing/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/loop_tree/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/energy/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/utils/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/external/ViennaRNA/*.cpp
)

# RNAstructure's parameter loader and energy functions
file(GLOB_RECURSE RNAstructureSources ${CMAKE_CURRENT_SOURCE_DIR}/external/RNAstructure/*.cpp)
set_source_files_properties(${RNAstructureSources} PROPERTIES COMPILE_OPTIONS ${KNOTERGY_NO_FMA})

add_library(KnotergyLib ${KnotergySources} ${RNAstructureSources})
add_library(Knotergy::Knotergy ALIAS KnotergyLib)

target_include_directories(KnotergyLib PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/external
)

if(MSVC)
    target_compile_options(KnotergyLib PRIVATE ${KNOTERGY_MSVC_WARNINGS})
    target_compile_definitions(KnotergyLib PRIVATE _CRT_NONSTDC_NO_WARNINGS)  # strdup
    # PUBLIC, because the headers need them too: they have text in UTF-8 and call std::getenv
    target_compile_options(KnotergyLib PUBLIC /utf-8)
    target_compile_definitions(KnotergyLib PUBLIC _CRT_SECURE_NO_WARNINGS)
endif()

# ------------------------- Link Libraries -------------------------
target_link_libraries(KnotergyLib
  PUBLIC
    nlohmann_json::nlohmann_json
    uni-algo::uni-algo
)

# The parameter files are looked up next to the sources or in <prefix>/share/knotergy
# (FileUtils::resolve_data_path), so they are installed with every project that has the library.
install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/params DESTINATION share/knotergy)

# As a dependency, Knotergy is the library above and nothing else: no executable, no tests and no
# format targets, which would clash with those of the project that is being built.
if(NOT KNOTERGY_IS_TOP_LEVEL)
    return()
endif()

# ------------------------ OpenMP Support -------------------------
find_package(OpenMP QUIET)

# ------------------------- Executable -------------------------
add_executable(${PROJECT_NAME} src/main.cpp)

target_link_libraries(${PROJECT_NAME}
    PRIVATE
        KnotergyLib
)
target_compile_options(${PROJECT_NAME} PRIVATE ${KNOTERGY_MSVC_WARNINGS})

if(OpenMP_CXX_FOUND)
    message(STATUS "OpenMP found: enabling parallel input processing")

    target_link_libraries(${PROJECT_NAME}
        PRIVATE
            OpenMP::OpenMP_CXX
    )

    target_compile_definitions(${PROJECT_NAME}
        PRIVATE
            KNOTERGY_ENABLE_PARALLEL
    )
else()
    message(STATUS "OpenMP not found: parallel input processing disabled")
endif()


# ------------------------ Platform-Specific Link Options -------------------------
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        target_link_options(${PROJECT_NAME} PRIVATE
            "$<$<CONFIG:Release>:-static-libstdc++>"
            "$<$<CONFIG:Release>:-static-libgcc>"
        )
    endif()

elseif(APPLE)
    target_link_options(${PROJECT_NAME} PRIVATE
        "$<$<CONFIG:Release>:-Wl,-dead_strip>"
    )
endif()


# ------------------------- Install -------------------------
install(TARGETS ${PROJECT_NAME} RUNTIME DESTINATION bin)

# -------------------------------------------------------------------
#                         clang-format
# -------------------------------------------------------------------

find_program(CLANG_FORMAT_EXE NAMES clang-format)

file(GLOB_RECURSE KNOTERGY_FORMAT_FILES
    CONFIGURE_DEPENDS
    "${CMAKE_SOURCE_DIR}/src/*.cpp"
    "${CMAKE_SOURCE_DIR}/src/*.hpp"
    "${CMAKE_SOURCE_DIR}/test/*.cpp"
    "${CMAKE_SOURCE_DIR}/test/*.hpp"
)

if(CLANG_FORMAT_EXE)
    add_custom_target(format
        COMMAND ${CLANG_FORMAT_EXE} -i ${KNOTERGY_FORMAT_FILES}
        COMMENT "Formatting C++ source files with clang-format"
        VERBATIM
    )

    add_custom_target(format-check
        COMMAND ${CLANG_FORMAT_EXE} --dry-run --Werror ${KNOTERGY_FORMAT_FILES}
        COMMENT "Checking C++ source formatting with clang-format"
        VERBATIM
    )
else()
    add_custom_target(format
        COMMAND ${CMAKE_COMMAND} -E echo "clang-format not found"
        COMMAND ${CMAKE_COMMAND} -E false
        VERBATIM
    )

    add_custom_target(format-check
        COMMAND ${CMAKE_COMMAND} -E echo "clang-format not found"
        COMMAND ${CMAKE_COMMAND} -E false
        VERBATIM
    )
endif()