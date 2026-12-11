find_package(Python3 COMPONENTS Interpreter REQUIRED)

add_executable(nco_unit_tests unit_tests.cpp)
target_link_libraries(nco_unit_tests PRIVATE nco_core)

add_test(NAME unit_tests COMMAND nco_unit_tests)

set(GOLDEN_SCRIPT ${CMAKE_CURRENT_SOURCE_DIR}/run_golden_tests.py)

set(GOLDEN_CASES
    alz_sin
    alz_cos
    alz_phase
    ck_sin
    ck_cos
    ck_phase
    krg
    alz_noinput
    ck_noinput
    alz_graph
    ck_graph
    alz_cu
    ck_cu
    sk_sin
    winfree_sin
    theta_sin
    sl_amp
    fhn_v
    vdp_x
    sl_graph_cu
    rossler_x
    lorenz_x
    gr_lambda0
    gr_lambda05
    gr_lambda1
    rossler_gr
)

foreach(case IN LISTS GOLDEN_CASES)
    add_test(
        NAME golden_${case}
        COMMAND ${Python3_EXECUTABLE} ${GOLDEN_SCRIPT}
                --build-dir ${CMAKE_BINARY_DIR}
                --case ${case}
    )
endforeach()
