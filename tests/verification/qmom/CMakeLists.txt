qmomkit_add_test_executable(test_wheeler_analytical wheeler_analytical.cpp)
qmomkit_register_source_logical_cases(test_wheeler_analytical verification "${CMAKE_CURRENT_LIST_DIR}/wheeler_analytical.cpp")
qmomkit_add_test_executable(test_wheeler_recurrence_exact wheeler_recurrence_exact.cpp)
qmomkit_register_source_logical_cases(test_wheeler_recurrence_exact verification "${CMAKE_CURRENT_LIST_DIR}/wheeler_recurrence_exact.cpp")
qmomkit_add_test_executable(test_hyperbolic_quadrature_exact hyperbolic_quadrature_exact.cpp)
qmomkit_register_source_logical_cases(test_hyperbolic_quadrature_exact verification "${CMAKE_CURRENT_LIST_DIR}/hyperbolic_quadrature_exact.cpp")
qmomkit_add_test_executable(test_generalized_quadrature_exact generalized_quadrature_exact.cpp)
qmomkit_register_source_logical_cases(test_generalized_quadrature_exact verification "${CMAKE_CURRENT_LIST_DIR}/generalized_quadrature_exact.cpp")
qmomkit_add_test_executable(test_tridiagonal_ql_graded tridiagonal_ql_graded.cpp)
qmomkit_register_source_logical_cases(test_tridiagonal_ql_graded verification "${CMAKE_CURRENT_LIST_DIR}/tridiagonal_ql_graded.cpp")
qmomkit_add_test_executable(test_hyperbolic_characteristic_speeds_exact hyperbolic_characteristic_speeds_exact.cpp)
qmomkit_register_source_logical_cases(test_hyperbolic_characteristic_speeds_exact verification "${CMAKE_CURRENT_LIST_DIR}/hyperbolic_characteristic_speeds_exact.cpp")
qmomkit_add_test_executable(test_adaptive_qmom adaptive_qmom.cpp)
qmomkit_register_source_logical_cases(test_adaptive_qmom verification "${CMAKE_CURRENT_LIST_DIR}/adaptive_qmom.cpp")
qmomkit_add_test_executable(test_qmom_moment_space_boundary moment_space_boundary.cpp)
qmomkit_register_source_logical_cases(test_qmom_moment_space_boundary verification "${CMAKE_CURRENT_LIST_DIR}/moment_space_boundary.cpp")
qmomkit_add_test_executable(test_qmom_quadrature_bounds quadrature_bounds.cpp)
qmomkit_register_source_logical_cases(test_qmom_quadrature_bounds verification "${CMAKE_CURRENT_LIST_DIR}/quadrature_bounds.cpp")
qmomkit_add_test_executable(test_qmom_scaling_and_support scaling_and_support.cpp)
qmomkit_register_source_logical_cases(test_qmom_scaling_and_support verification "${CMAKE_CURRENT_LIST_DIR}/scaling_and_support.cpp")
qmomkit_add_test_executable(test_qmom_compute_failures qmom_compute_failures.cpp)
foreach(case_name IN ITEMS negative_zeroth_moment negative_variance insufficient_moments insufficient_moments_bounded_adaptive non_finite_moment_bounded_adaptive zero_node_count)
    string(REPLACE "_" " " case_label "${case_name}")
    qmomkit_register_test_case(test_qmom_compute_failures "verification_qmom_compute_failure_${case_name}" verification "${case_label}")
endforeach()

add_executable(qmom_analytical_verification qmom_analytical.cpp)
target_link_libraries(qmom_analytical_verification PRIVATE qmomkit)
foreach(case_name IN ITEMS single_dirac two_node_discrete three_node_discrete uniform_n2 uniform_n3 exponential_n2 exponential_n3
                           gaussian_n2 gaussian_n3 hyperbolic_gaussian_n1 hyperbolic_gaussian_n2 hyperbolic_normal_distribution_n2)
    add_test(
        NAME verification_qmom_analytical_${case_name}
        COMMAND
            qmom_analytical_verification
            ${CMAKE_CURRENT_LIST_DIR}/${case_name}.qmom
            ${case_name}
    )
    set_tests_properties(verification_qmom_analytical_${case_name} PROPERTIES LABELS verification TIMEOUT ${QMOMKIT_TEST_TIMEOUT_SECONDS})
endforeach()
