cmake_minimum_required(VERSION 3.18)
project(choi_exact VERSION 0.2.0 LANGUAGES CXX)
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
if(POLICY CMP0167)
    cmake_policy(SET CMP0167 NEW)  # find_package(Boost) uses Boost's own CMake config
endif()

option(CHOI_BUILD_TESTS "Build the tests" ON)
option(CHOI_FAST_TESTS "Compile the test suite at -O1: about a third faster to build, at most a few percent slower to run" OFF)
option(CHOI_BUILD_PYTHON "Build the exact_max_rectangle Python extension module (issue #48)" OFF)
set(PRS_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../pedestrian-ray-shooting" CACHE PATH
    "Local checkout of pedestrian-ray-shooting (fetched from GitHub if absent)")
set(PROJECTMIR_SRC "${CMAKE_CURRENT_SOURCE_DIR}/../ProjectMIR/cpp/src" CACHE PATH
    "Optional: sources of ProjectMIR, an earlier exact solver (not public), for a cross-check in test_algebraic")

if(NOT CHOI_BUILD_TESTS AND NOT TARGET prs::prs AND NOT EXISTS "${PRS_SOURCE_DIR}/CMakeLists.txt")
    find_package(pedestrian_ray_shooting 0.2.1 CONFIG QUIET)
endif()
if(NOT TARGET prs::prs)
    set(PRS_BUILD_TESTS OFF)
    set(PRS_BUILD_TOOLS OFF)
    if(EXISTS "${PRS_SOURCE_DIR}/CMakeLists.txt")
        add_subdirectory("${PRS_SOURCE_DIR}" prs EXCLUDE_FROM_ALL)
    else()
        include(FetchContent)
        FetchContent_Declare(prs
            GIT_REPOSITORY https://github.com/DanielJG123/pedestrian-ray-shooting.git
            GIT_TAG 8c4e5962b5a4efffa617d3fba3e7f15522e2a6d9)  # v0.2.1
        FetchContent_MakeAvailable(prs)
        set(PRS_SOURCE_DIR "${prs_SOURCE_DIR}")  # its tests/ holds helpers the tests include
        # Match the local checkout path: consumers install ray shooting separately.
        set_property(DIRECTORY "${PRS_SOURCE_DIR}" PROPERTY EXCLUDE_FROM_ALL ON)
    endif()
endif()

find_package(Threads REQUIRED)
include(cmake/ChoiDependencies.cmake)
if(NOT TARGET choi::dependencies)
    message(FATAL_ERROR "choi_exact requires the FLINT 3 and MPFR development files")
endif()

add_library(choi INTERFACE)
add_library(choi::choi ALIAS choi)
target_include_directories(choi INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_link_libraries(choi INTERFACE choi::dependencies)
target_compile_features(choi INTERFACE cxx_std_17)

if(NOT CHOI_BUILD_PYTHON)
    set(choi_config_dir "${CMAKE_INSTALL_LIBDIR}/cmake/choi_exact")
    configure_package_config_file(cmake/choi_exactConfig.cmake.in
        "${CMAKE_CURRENT_BINARY_DIR}/choi_exactConfig.cmake"
        INSTALL_DESTINATION "${choi_config_dir}")
    write_basic_package_version_file(
        "${CMAKE_CURRENT_BINARY_DIR}/choi_exactConfigVersion.cmake"
        COMPATIBILITY SameMinorVersion
        ARCH_INDEPENDENT)

    install(DIRECTORY include/choi DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
    install(TARGETS choi EXPORT ChoiExactTargets)
    install(EXPORT ChoiExactTargets NAMESPACE choi:: DESTINATION "${choi_config_dir}")
    install(FILES
        "${CMAKE_CURRENT_BINARY_DIR}/choi_exactConfig.cmake"
        "${CMAKE_CURRENT_BINARY_DIR}/choi_exactConfigVersion.cmake"
        cmake/ChoiDependencies.cmake
        DESTINATION "${choi_config_dir}")
    install(FILES LICENSE DESTINATION "${CMAKE_INSTALL_DOCDIR}")
endif()

if(CHOI_BUILD_PYTHON)
    find_package(Python 3.9 REQUIRED COMPONENTS Interpreter Development.Module)
    execute_process(
        COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
        OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE _choi_nb_dir
        RESULT_VARIABLE _choi_nb_rc
        ERROR_QUIET)
    if(_choi_nb_rc EQUAL 0 AND EXISTS "${_choi_nb_dir}")
        list(PREPEND CMAKE_PREFIX_PATH "${_choi_nb_dir}")
    endif()
    find_package(nanobind CONFIG QUIET)
    if(NOT nanobind_FOUND)
        include(FetchContent)
        FetchContent_Declare(nanobind
            GIT_REPOSITORY https://github.com/wjakob/nanobind.git
            GIT_TAG v2.4.0)
        FetchContent_MakeAvailable(nanobind)
    endif()
    nanobind_add_module(_core NB_STATIC NOMINSIZE python/src/bindings.cpp)
    target_link_libraries(_core PRIVATE choi::choi)
    if(NOT MSVC)
        target_compile_options(_core PRIVATE -Wall -Wextra)
    endif()
    install(TARGETS _core LIBRARY DESTINATION exact_max_rectangle RUNTIME DESTINATION exact_max_rectangle)
endif()

if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
    set(CPACK_GENERATOR "TGZ")
    set(CPACK_PACKAGE_NAME "exact-max-rectangle")
    set(CPACK_PACKAGE_FILE_NAME "${CPACK_PACKAGE_NAME}-${PROJECT_VERSION}")
    set(CPACK_RESOURCE_FILE_LICENSE "${CMAKE_CURRENT_SOURCE_DIR}/LICENSE")
    include(CPack)
endif()

if(CHOI_BUILD_TESTS)
    if(NOT EXISTS "${PRS_SOURCE_DIR}/tests/polygons.hpp")
        message(FATAL_ERROR "CHOI_BUILD_TESTS requires PRS_SOURCE_DIR to point to the ray-shooting sources")
    endif()
    enable_testing()
    set(split_tests test_b_reference test_pattern_reference test_parallel test_shared_families test_largest test_ties)
    set(tests test_algebraic test_algebraic_rays test_staircase test_event_catalogue test_maintained_staircase test_double_staircase test_staircase_construction test_coincident_events test_order_labels test_b_reference test_type_a test_type_b1 test_type_b2 test_type_b3 test_type_cd test_type_f test_pattern_reference test_largest test_area_bounds test_shared_families test_parallel test_ties test_general_position test_regressions)
    foreach(t ${tests})
        add_executable(${t} tests/${t}.cpp)
        target_link_libraries(${t} PRIVATE choi::choi)
        target_include_directories(${t} PRIVATE ${PRS_SOURCE_DIR}/tests)
        if(NOT MSVC)
            target_compile_options(${t} PRIVATE -Wall -Wextra)
            if(CHOI_FAST_TESTS)
                target_compile_options(${t} PRIVATE -O1)  # after the build type's -O3, so it wins
            endif()
        endif()
        if(t STREQUAL "test_type_f")
            add_test(NAME ${t} COMMAND ${t} 7 3)
        elseif(NOT t IN_LIST split_tests)
            add_test(NAME ${t} COMMAND ${t})
        endif()
    endforeach()
    # Issue #61: invalid selectors must fail, not run zero checks and pass (each exits at once).
    add_test(NAME test_type_cd_rejects_index COMMAND test_type_cd 3 C 3)
    add_test(NAME test_type_cd_rejects_type COMMAND test_type_cd 3 X)
    add_test(NAME test_type_cd_rejects_count COMMAND test_type_cd three)
    set_tests_properties(test_type_cd_rejects_index test_type_cd_rejects_type test_type_cd_rejects_count PROPERTIES WILL_FAIL TRUE)
    # Issue #61: the advertised count range holds at its boundary; the selected polygon runs alone.
    add_test(NAME test_type_cd_boundary_count COMMAND test_type_cd 2147483647 C 2147483646)
    # The heaviest tests run as one entry per polygon (or two halves): the same checks as one
    # run of their default, spread over the cores by ctest -j (issue #8). COST (seconds alone,
    # roughly) makes ctest start the longest first, before it has timings of its own.
    foreach(s 0 1 2)
        add_test(NAME test_b_reference_${s} COMMAND test_b_reference 3 ${s})
        add_test(NAME test_pattern_reference_${s} COMMAND test_pattern_reference 3 ${s})
        add_test(NAME test_parallel_${s} COMMAND test_parallel 3 8 ${s})
    endforeach()
    add_test(NAME test_parallel_convex COMMAND test_parallel --convex 8)
    foreach(s 0 1 2 3 4 5)
        add_test(NAME test_shared_families_${s} COMMAND test_shared_families 6 ${s})
    endforeach()
    foreach(s 0 1)
        add_test(NAME test_largest_${s} COMMAND test_largest 2 ${s})
    endforeach()
    add_test(NAME test_ties_0_to_2 COMMAND test_ties 3 4 0)
    add_test(NAME test_ties_3_to_5 COMMAND test_ties 6 4 3)
    set_tests_properties(test_pattern_reference_0 PROPERTIES COST 80)
    set_tests_properties(test_type_f test_ties_0_to_2 test_ties_3_to_5 PROPERTIES COST 60)
    set_tests_properties(test_b_reference_0 test_b_reference_1 test_b_reference_2 PROPERTIES COST 40)
    # A quick tier for edits in progress: ctest -L quick (a few seconds each).
    set_tests_properties(test_algebraic test_algebraic_rays test_staircase test_order_labels test_type_a test_area_bounds
                         test_type_b3 test_type_cd test_coincident_events test_general_position test_type_b2 test_type_b1 test_regressions
                         PROPERTIES LABELS quick)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
        add_test(NAME test_general_corpus COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_general_corpus.py")
        add_test(NAME test_gallery COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_gallery.py")
        add_test(NAME test_profile_runner COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_profile_runner.py")
        add_test(NAME test_profile_archive COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_profile_archive.py")
        add_test(NAME check_profile_archive COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/tools/profile_archive.py" check)
        add_test(NAME test_perf_hotspots COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_perf_hotspots.py")
        add_test(NAME test_realistic_corpus COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_realistic_corpus.py")
        add_test(NAME test_convex_reference COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_convex_reference.py")
        add_test(NAME test_pr_performance_tools COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_pr_performance_tools.py")
        add_test(NAME test_notched_family COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_notched_family.py")
        set_tests_properties(test_general_corpus test_gallery test_profile_runner test_profile_archive check_profile_archive
                             test_perf_hotspots test_realistic_corpus test_convex_reference test_pr_performance_tools
                             test_notched_family
                             PROPERTIES LABELS quick)
    endif()
    add_executable(check_b1_pinwheel_ends EXCLUDE_FROM_ALL tests/check_b1_pinwheel_ends.cpp)
    target_link_libraries(check_b1_pinwheel_ends PRIVATE choi::choi)
    target_include_directories(check_b1_pinwheel_ends PRIVATE ${PRS_SOURCE_DIR}/tests)
    add_executable(experiment_f_feasibility EXCLUDE_FROM_ALL tests/experiment_f_feasibility.cpp)
    target_link_libraries(experiment_f_feasibility PRIVATE choi::choi)
    target_include_directories(experiment_f_feasibility PRIVATE ${PRS_SOURCE_DIR}/tests)
    # Production C, D and E against the pattern reference (heavy; more polygons by hand). The
    # suite runs it on polygon 2, the dedicated D2 witness (review 5).
    add_executable(test_cde_vs_reference tests/test_cde_vs_reference.cpp)
    target_link_libraries(test_cde_vs_reference PRIVATE choi::choi)
    target_include_directories(test_cde_vs_reference PRIVATE ${PRS_SOURCE_DIR}/tests)
    add_test(NAME test_cde_vs_reference_2 COMMAND test_cde_vs_reference 3 2)
    set_tests_properties(test_cde_vs_reference_2 PROPERTIES COST 60)
    # The B3 witness of spec/03 3.18 against the pattern reference.
    add_executable(check_e2_witness EXCLUDE_FROM_ALL tests/check_e2_witness.cpp)
    target_link_libraries(check_e2_witness PRIVATE choi::choi)
    target_include_directories(check_e2_witness PRIVATE ${PRS_SOURCE_DIR}/tests)
    add_executable(experiment_largest_f EXCLUDE_FROM_ALL tests/experiment_largest_f.cpp)
    target_link_libraries(experiment_largest_f PRIVATE choi::choi)
    target_include_directories(experiment_largest_f PRIVATE ${PRS_SOURCE_DIR}/tests)
    add_executable(choi_benchmark EXCLUDE_FROM_ALL tests/choi_benchmark.cpp)
    target_link_libraries(choi_benchmark PRIVATE choi::choi)
    # Issue #3: the solvers on collinear input, against the perturbation limit.
    add_executable(experiment_collinear EXCLUDE_FROM_ALL tests/experiment_collinear.cpp)
    target_link_libraries(experiment_collinear PRIVATE choi::choi)
    target_include_directories(experiment_collinear PRIVATE ${PRS_SOURCE_DIR}/tests)
    # Issue #42: polygons with isolated feasible orientations, solvers against the references.
    add_executable(experiment_singletons EXCLUDE_FROM_ALL tests/experiment_singletons.cpp)
    target_link_libraries(experiment_singletons PRIVATE choi::choi)
    target_include_directories(experiment_singletons PRIVATE ${PRS_SOURCE_DIR}/tests)
    add_executable(experiment_largest EXCLUDE_FROM_ALL tests/experiment_largest.cpp)
    target_link_libraries(experiment_largest PRIVATE choi::choi)
    target_include_directories(experiment_largest PRIVATE ${PRS_SOURCE_DIR}/tests)
    add_executable(experiment_assembly EXCLUDE_FROM_ALL tests/experiment_assembly.cpp)
    target_link_libraries(experiment_assembly PRIVATE choi::choi)
    # Issue #165: where root finding and exact algebraic arithmetic spend their time, per type.
    add_executable(experiment_root_profile EXCLUDE_FROM_ALL tests/experiment_root_profile.cpp)
    target_link_libraries(experiment_root_profile PRIVATE choi::choi)
    target_compile_definitions(experiment_root_profile PRIVATE CHOI_ROOT_PROFILE)
    # Issues #152, #165: the pruned solver started from a lower bound on the largest area.
    add_executable(experiment_lower_bound EXCLUDE_FROM_ALL tests/experiment_lower_bound.cpp)
    target_link_libraries(experiment_lower_bound PRIVATE choi::choi)
    target_compile_definitions(experiment_lower_bound PRIVATE CHOI_ROOT_PROFILE)  # cold memos per run
    add_executable(experiment_type_bounds EXCLUDE_FROM_ALL tests/experiment_type_bounds.cpp)
    target_link_libraries(experiment_type_bounds PRIVATE choi::choi)
    target_include_directories(experiment_type_bounds PRIVATE ${PRS_SOURCE_DIR}/tests)
    # Experiments on the staircase construction, separate from the suite.
    add_executable(experiment_staircase_traversal EXCLUDE_FROM_ALL tests/test_staircase_traversal.cpp)
    target_link_libraries(experiment_staircase_traversal PRIVATE choi::choi)
    target_include_directories(experiment_staircase_traversal PRIVATE ${PRS_SOURCE_DIR}/tests)
    add_executable(experiment_staircase_witness EXCLUDE_FROM_ALL tests/witness_staircase.cpp)
    target_link_libraries(experiment_staircase_witness PRIVATE choi::choi)
    target_include_directories(experiment_staircase_witness PRIVATE ${PRS_SOURCE_DIR}/tests)
    if(EXISTS "${PROJECTMIR_SRC}/event_angle.hpp")
        find_package(Boost 1.70 REQUIRED)
        target_include_directories(test_algebraic PRIVATE ${PROJECTMIR_SRC})
        target_link_libraries(test_algebraic PRIVATE Boost::headers)
        target_compile_definitions(test_algebraic PRIVATE CHOI_CROSSCHECK_PROJECTMIR=1)
    endif()
    # Experiments, references beyond the suite, and the benchmark are not in the default build
    # (issue #8): cmake --build build --target experiments (or one of them by name).
    add_custom_target(experiments DEPENDS experiment_collinear experiment_singletons check_b1_pinwheel_ends experiment_f_feasibility check_e2_witness experiment_largest_f choi_benchmark experiment_largest experiment_assembly experiment_type_bounds experiment_staircase_traversal experiment_staircase_witness)
endif()
