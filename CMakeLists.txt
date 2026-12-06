cmake_minimum_required(VERSION 3.16)
project(nonlinear_coupled_oscillators LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

find_package(GSL REQUIRED)

add_library(nco_core STATIC
    src/config.cpp
    src/models.cpp
    src/filenames.cpp
    src/topology.cpp
    src/initial_conditions.cpp
    src/analysis.cpp
    src/legacy.cpp
    src/solver.cpp
    src/cli.cpp
)

target_include_directories(nco_core PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)
target_link_libraries(nco_core PUBLIC GSL::gsl GSL::gslcblas m)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(nco_core PRIVATE -Wall -Wextra)
endif()

add_executable(nco src/main.cpp)
target_link_libraries(nco PRIVATE nco_core)

set(NCO_WRAPPERS
    alz_no_input_needed
    closed_kuramoto_no_input_needed
    alz_graph
    closed_kuramoto_graph
    alz_control_units
    closed_kuramoto_control_units
    alz_control_units_cumulative
    closed_kuramoto_control_units_cumulative
    alz
    closed_kuramoto
    kuramoto_random_graph
    sakaguchi_kuramoto
    winfree
    theta_neuron
    stuart_landau
    fitzhugh_nagumo
    van_der_pol
    rossler
    lorenz
)

foreach(wrapper IN LISTS NCO_WRAPPERS)
    add_executable(${wrapper} src/wrappers/${wrapper}.cpp)
    target_include_directories(${wrapper} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src/wrappers)
    target_link_libraries(${wrapper} PRIVATE nco_core)
endforeach()

option(NCO_BUILD_TESTS "Build the golden-output test suite" ON)
if(NCO_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()
