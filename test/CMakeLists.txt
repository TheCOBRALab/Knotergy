cmake_minimum_required(VERSION 3.15)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include(GoogleTest)

set(TEST_TARGET KnotergyTests)

file(GLOB SOURCES
    tests/*.cpp
)

add_executable(${TEST_TARGET} ${SOURCES})

# These redo some of RNAstructure's arithmetic, so they follow the rule of external/RNAstructure: no
# fused multiply-add.
set_source_files_properties(tests/test_rnastructure.cpp tests/test_rnastructure_eval.cpp
    PROPERTIES COMPILE_OPTIONS ${KNOTERGY_NO_FMA})

target_link_libraries(${TEST_TARGET} PUBLIC
    gtest_main
    KnotergyLib
)
target_include_directories(${TEST_TARGET} PRIVATE ${CMAKE_SOURCE_DIR}/src)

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

# Bit-for-bit comparison of the parameter loader with RNAstructure's own (see
# tools/rnastructure_parity). Only built when it is given an RNAstructure source tree.
set(KNOTERGY_RNASTRUCTURE_SOURCE "" CACHE PATH "RNAstructure source tree for the parity test")
if(KNOTERGY_RNASTRUCTURE_SOURCE)
    set(PARITY_DIR ${CMAKE_SOURCE_DIR}/tools/rnastructure_parity)

    add_executable(knotergy_dump ${PARITY_DIR}/knotergy_dump.cpp)
    target_link_libraries(knotergy_dump PRIVATE KnotergyLib)

    add_executable(rnastructure_dump
        ${PARITY_DIR}/rnastructure_dump.cpp
        ${KNOTERGY_RNASTRUCTURE_SOURCE}/src/rna_library.cpp
        ${KNOTERGY_RNASTRUCTURE_SOURCE}/src/common_utils.cpp)
    target_include_directories(rnastructure_dump PRIVATE ${KNOTERGY_RNASTRUCTURE_SOURCE}/src)
    target_compile_options(rnastructure_dump PRIVATE -w -O2)

    add_test(NAME RNAstructureParity
        COMMAND ${CMAKE_COMMAND}
            -DRS_DUMP=$<TARGET_FILE:rnastructure_dump>
            -DTR_DUMP=$<TARGET_FILE:knotergy_dump>
            -DDATA=${KNOTERGY_RNASTRUCTURE_SOURCE}/data_tables
            -DOUT=${CMAKE_CURRENT_BINARY_DIR}/parity
            -P ${PARITY_DIR}/compare.cmake)
endif()
