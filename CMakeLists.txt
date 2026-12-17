cmake_minimum_required(VERSION 3.16)
project(nonlinear_coupled_oscillators VERSION 1.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

find_package(GSL REQUIRED)

option(NCO_ENABLE_SANITIZERS "Enable Address and Undefined Behavior Sanitizers" OFF)
option(NCO_STATIC_LINK "Fully static-link executables (including glibc)" ON)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-Wall -Wextra)
    if(NCO_STATIC_LINK AND NOT APPLE)
        set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -static")
    elseif(NOT APPLE)
        set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -static-libstdc++ -static-libgcc")
    endif()
    if(NOT APPLE)
        set(GSL_STATIC_LINKER_FLAGS "-Wl,-Bstatic -lgsl -lgslcblas")
    else()
        set(GSL_STATIC_LINKER_FLAGS "-lgsl -lgslcblas")
    endif()
endif()

if(NCO_ENABLE_SANITIZERS)
    add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer)
    add_link_options(-fsanitize=address,undefined)
endif()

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
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
    ${GSL_INCLUDE_DIRS}
)
target_compile_definitions(nco_core PUBLIC
    NCO_VERSION_STRING="${PROJECT_VERSION}"
)
target_link_libraries(nco_core PUBLIC ${GSL_STATIC_LINKER_FLAGS} m)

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

include(GNUInstallDirs)

install(TARGETS nco ${NCO_WRAPPERS}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
install(TARGETS nco_core
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
)
install(DIRECTORY include/nco
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)

option(NCO_BUILD_TESTS "Build the golden-output test suite" ON)
if(NCO_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()
