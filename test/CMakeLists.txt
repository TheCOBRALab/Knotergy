cmake_minimum_required(VERSION 3.15)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include(GoogleTest)

set(TEST_TARGET KnotergyTests)

# See "The test folder" in CONTRIBUTING.md
file(GLOB_RECURSE SOURCES CONFIGURE_DEPENDS tests/*.cpp)

add_executable(${TEST_TARGET} ${SOURCES})

# These redo some of RNAstructure's arithmetic, so they follow the rule of external/RNAstructure: no
# fused multiply-add.
file(GLOB RNASTRUCTURE_SOURCES tests/external/test_rnastructure_*.cpp)
set_source_files_properties(${RNASTRUCTURE_SOURCES} PROPERTIES COMPILE_OPTIONS ${KNOTERGY_NO_FMA})

target_link_libraries(${TEST_TARGET} PUBLIC
    gtest_main
    KnotergyLib
)
# For "helpers/..."
target_include_directories(${TEST_TARGET} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)

# Conditionally apply sanitizers if in Debug mode (there are none for Windows)
if(CMAKE_BUILD_TYPE STREQUAL "Debug" AND NOT WIN32)
    message(STATUS "Debug build detected in test target, enabling sanitizers")
    target_compile_options(${TEST_TARGET} PRIVATE        
        -fsanitize=address,undefined
        -fno-sanitize-recover=all
        -fno-omit-frame-pointer
    )
    target_link_options(${TEST_TARGET} PRIVATE         
        -fsanitize=address,undefined
        -fno-sanitize-recover=all
    )
endif()

gtest_discover_tests(${TEST_TARGET}
    DISCOVERY_MODE PRE_TEST
    EXTRA_ARGS --gtest_color=yes
)

# The program itself, as it is started from a terminal. The Ψ is for Windows, where the arguments of
# main() are not UTF-8 (see WindowsConsole.hpp).
add_test(NAME Program.FolderNameWithPsi
    COMMAND Knotergy -s GGACAAAAGUCC -r "((((....))))" -P "${CMAKE_SOURCE_DIR}/params/RNAstructure/Ψ")
add_test(NAME Program.ParallelJobs
    COMMAND Knotergy -i "${CMAKE_SOURCE_DIR}/templates/sample_input.fa" -j 2)
