cmake_minimum_required(VERSION 3.16)
project(LocatorCalibration LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

add_compile_options(-Wall -Wextra -Wno-unused-parameter)

# Original seed probe: prints the two 2 V readings of a measurements.csv.
add_executable(fixture_probe fixture_probe.cpp)
target_compile_features(fixture_probe PRIVATE cxx_std_17)

# Reusable calibration review tool.
set(CALIB_SOURCES
    src/main.cpp
    src/project.cpp
    src/fem.cpp
    src/analysis.cpp
    src/report.cpp
)
add_executable(calib_review ${CALIB_SOURCES})
target_compile_features(calib_review PRIVATE cxx_std_17)

# AddressSanitizer/UBSan build of the same tool for the required clean paths.
option(CALIB_BUILD_ASAN "Build calib_review_asan with AddressSanitizer/UBSan" ON)
if(CALIB_BUILD_ASAN)
    add_executable(calib_review_asan ${CALIB_SOURCES})
    target_compile_features(calib_review_asan PRIVATE cxx_std_17)
    target_compile_options(calib_review_asan PRIVATE
        -fsanitize=address,undefined -fno-omit-frame-pointer -fno-optimize-sibling-calls)
    target_link_options(calib_review_asan PRIVATE
        -fsanitize=address,undefined)
endif()

enable_testing()

set(PROJ_ROOT "${CMAKE_CURRENT_SOURCE_DIR}")

add_test(NAME fixture_a COMMAND fixture_probe "${PROJ_ROOT}/cases/inspection_a/measurements.csv")
add_test(NAME fixture_b COMMAND fixture_probe "${PROJ_ROOT}/cases/inspection_b/measurements.csv")

# Numerical acceptance: three mesh levels, 2% field / 1% integral / order >= 1.8.
add_test(NAME verify_inspection_a
    COMMAND calib_review verify --root "${PROJ_ROOT}" --case inspection_a --format json)
add_test(NAME verify_inspection_b
    COMMAND calib_review verify --root "${PROJ_ROOT}" --case inspection_b --format json)

# Full sheet -> usable intervals + readback answers + ledger.
add_test(NAME review_full
    COMMAND calib_review review --root "${PROJ_ROOT}"
            --out "${CMAKE_BINARY_DIR}/calib_output" --format json)
set_tests_properties(review_full PROPERTIES FIXTURES_SETUP calib_ledger_fixture)

add_test(NAME query_batch
    COMMAND calib_review query --root "${PROJ_ROOT}"
            --requests "${PROJ_ROOT}/readback_requests.csv" --format json)

add_test(NAME query_single_with_reading
    COMMAND calib_review query --root "${PROJ_ROOT}"
            --installation inspection_a --footprint far --volt 1.55
            --mean-um 3.102 --format json)

add_test(NAME holdover_decision
    COMMAND calib_review holdover --root "${PROJ_ROOT}" --format json)

add_test(NAME guard_stage
    COMMAND calib_review guard --root "${PROJ_ROOT}" --format json)

add_test(NAME ledger_lookup
    COMMAND calib_review ledger --csv "${CMAKE_BINARY_DIR}/calib_output/approved_intervals.csv")
set_tests_properties(ledger_lookup PROPERTIES FIXTURES_REQUIRED calib_ledger_fixture)

if(CALIB_BUILD_ASAN)
    set(ASAN_WRAPPER "${CMAKE_CURRENT_SOURCE_DIR}/tests/asan_run.sh")
    # Full review in one ASan process: both baseline clamping records (with the
    # three-grid FEM verification and candidate review), the floating guard-ring
    # downshift path, and the insufficient-evidence -> independent ruler path.
    add_test(NAME asan_review_paths
        COMMAND bash "${ASAN_WRAPPER}"
                $<TARGET_FILE:calib_review_asan> review --root "${PROJ_ROOT}"
                --out "${CMAKE_BINARY_DIR}/asan_output" --format json)
    set_tests_properties(asan_review_paths PROPERTIES
        TIMEOUT 900)
    add_test(NAME asan_verify_a
        COMMAND bash "${ASAN_WRAPPER}"
                $<TARGET_FILE:calib_review_asan> verify --root "${PROJ_ROOT}"
                --case inspection_a --format json)
    set_tests_properties(asan_verify_a PROPERTIES TIMEOUT 900)
    add_test(NAME asan_verify_b
        COMMAND bash "${ASAN_WRAPPER}"
                $<TARGET_FILE:calib_review_asan> verify --root "${PROJ_ROOT}"
                --case inspection_b --format json)
    set_tests_properties(asan_verify_b PROPERTIES TIMEOUT 900)
endif()
