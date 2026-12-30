cmake_minimum_required(VERSION 3.22)
project(gravlens VERSION 3.0 LANGUAGES C)

set(CMAKE_C_STANDARD 17 CACHE STRING "ISO C language standard")
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
option(ENABLE_SANITIZERS "Enable address and undefined-behaviour sanitizers" OFF)

if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
  add_compile_options(-Wall -Wextra -Wpedantic -Wconversion -Wshadow)
  if(ENABLE_SANITIZERS)
    add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer)
    add_link_options(-fsanitize=address,undefined)
  endif()
elseif(ENABLE_SANITIZERS)
  message(FATAL_ERROR "Sanitizer preset requires GCC or Clang")
endif()

add_library(lensing STATIC
  src/lens.c
  src/fermat.c
  src/point_solver.c
  src/ray_tracing.c
)
target_include_directories(lensing PUBLIC include)
if(NOT MSVC)
  target_link_libraries(lensing PUBLIC m)
endif()

add_executable(lens src/main.c src/simulation.c src/output.c)
target_link_libraries(lens PRIVATE lensing)
add_executable(b1555 src/b1555.c src/b1555_model.c src/b1555_fit.c src/b1555_report.c src/output.c)
target_link_libraries(b1555 PRIVATE lensing)

include(CTest)
if(BUILD_TESTING)
  add_executable(test_lens tests/test_lens.c)
  target_link_libraries(test_lens PRIVATE lensing)
  add_test(NAME lens_physics COMMAND test_lens)

  add_executable(test_point_solver tests/test_point_solver.c)
  target_link_libraries(test_point_solver PRIVATE lensing)
  add_test(NAME point_solver COMMAND test_point_solver)

  # Preserve original regression tests. They invoke ./lens and ./b1555.
  find_program(POSIX_SH NAMES sh REQUIRED)
  add_test(NAME cli_regression COMMAND "${POSIX_SH}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_cli.sh")
  set_tests_properties(cli_regression PROPERTIES WORKING_DIRECTORY "$<TARGET_FILE_DIR:lens>")
  add_test(NAME b1555_regression COMMAND "${POSIX_SH}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_b1555.sh")
  set_tests_properties(b1555_regression PROPERTIES WORKING_DIRECTORY "$<TARGET_FILE_DIR:b1555>")
endif()

# Generated outputs never overwrite the supplied reference results.
set(OUTPUT_DIR "${CMAKE_CURRENT_SOURCE_DIR}/output")
set(B1555_PREFIX "${OUTPUT_DIR}/b1555/b1555")
set(QUAD_PREFIX "${OUTPUT_DIR}/quad/quad")

add_custom_target(run_b1555
  COMMAND "${CMAKE_COMMAND}" -E make_directory "${OUTPUT_DIR}/b1555"
  COMMAND "$<TARGET_FILE:b1555>" "${B1555_PREFIX}"
  DEPENDS b1555
  USES_TERMINAL VERBATIM)
add_custom_target(run_quad
  COMMAND "${CMAKE_COMMAND}" -E make_directory "${OUTPUT_DIR}/quad"
  COMMAND "$<TARGET_FILE:lens>" --prefix "${QUAD_PREFIX}" --time-delay-distance 1000 --fermat-grid 200
  DEPENDS lens
  USES_TERMINAL VERBATIM)

find_package(Python3 QUIET COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  add_custom_target(plot_b1555
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tools/plot_b1555.py" "${B1555_PREFIX}"
    DEPENDS run_b1555
    USES_TERMINAL VERBATIM)
  add_custom_target(plot_quad
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tools/plot_lens.py" "${QUAD_PREFIX}"
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tools/plot_arrival.py" "${QUAD_PREFIX}"
    DEPENDS run_quad
    USES_TERMINAL VERBATIM)
else()
  message(STATUS "Python 3 not found; plotting targets disabled")
endif()
