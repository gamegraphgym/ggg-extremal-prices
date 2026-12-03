cmake_minimum_required(VERSION 3.16)
project(ggg_extremal_prices VERSION 0.1.0 LANGUAGES CXX)

if(POLICY CMP0167)
    cmake_policy(SET CMP0167 NEW)
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# ggg (installed; point CMAKE_PREFIX_PATH at its prefix) and the Boost component of its command-line tools
find_package(Boost 1.71 REQUIRED CONFIG COMPONENTS program_options)
find_package(GameGraphGym REQUIRED CONFIG)
find_package(Threads REQUIRED) # the extended variant's --threads

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

# The solver, as a library for the tool and the tests; its options (add_options, set_options) use program_options
add_library(ggg_extremal_prices src/solver.cpp)
target_include_directories(ggg_extremal_prices PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(ggg_extremal_prices PUBLIC GameGraphGym::ggg Boost::program_options Threads::Threads)

# The command-line interface of ggg's parity solvers (GGG_PARITY_SOLVER_MAIN), one tool per variant
foreach(variant IN ITEMS extremal_prices extremal_prices_paper_opt extremal_prices_extended)
    add_executable(ggg_parity_solver_${variant} tools/${variant}.cpp)
    target_link_libraries(ggg_parity_solver_${variant} PRIVATE ggg_extremal_prices)
    install(TARGETS ggg_parity_solver_${variant} RUNTIME DESTINATION bin)
endforeach()

include(CTest)
if(BUILD_TESTING)
    add_subdirectory(tests)
endif()
