cmake_minimum_required(VERSION 3.14)
project(softrobot LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(SOFTROBOT_BUILD_EXAMPLES    "Build the example NMPC programs (needs Crocoddyl)"   ON)
option(SOFTROBOT_BUILD_EXPERIMENTS "Build the paper experiment programs (needs Crocoddyl)" ON)
option(SOFTROBOT_BUILD_TESTS       "Build the Eigen-only unit tests"                     ON)

find_package(Eigen3 3.3 REQUIRED NO_MODULE)

# Experiments and examples write CSVs straight into the repository's data/ folder,
# which is where the MATLAB and Python plotting scripts read them from.
get_filename_component(SOFTROBOT_REPO_ROOT "${PROJECT_SOURCE_DIR}/.." ABSOLUTE)
set(SOFTROBOT_DATA_DIR  "${SOFTROBOT_REPO_ROOT}/data"          CACHE PATH "Where experiments write CSV output")
set(SOFTROBOT_NOTES_DIR "${SOFTROBOT_REPO_ROOT}/results/notes" CACHE PATH "Where experiments write text summaries")

# ---------------------------------------------------------------------------
# Header-only GVS utilities (Lie-group operators, Magnus expansion, quadrature)
# ---------------------------------------------------------------------------
add_library(softrobot_utils INTERFACE)
target_include_directories(softrobot_utils INTERFACE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(softrobot_utils INTERFACE Eigen3::Eigen)

# ---------------------------------------------------------------------------
# Crocoddyl action models + programs
# ---------------------------------------------------------------------------
find_package(crocoddyl QUIET)
find_package(mim_solvers QUIET)

if(crocoddyl_FOUND)
  add_library(softrobot
    src/action_model_inverted_pendulum.cpp
    src/action_model_soft_link.cpp
    src/action_model_r_soft_link.cpp
  )
  target_link_libraries(softrobot PUBLIC softrobot_utils crocoddyl::crocoddyl)
  target_compile_definitions(softrobot PUBLIC
    SOFTROBOT_DATA_DIR="${SOFTROBOT_DATA_DIR}"
    SOFTROBOT_NOTES_DIR="${SOFTROBOT_NOTES_DIR}")
  set_target_properties(softrobot PROPERTIES POSITION_INDEPENDENT_CODE ON)

  # softrobot_program(<name> <source> [NEEDS_MIM])
  function(softrobot_program name source)
    cmake_parse_arguments(ARG "NEEDS_MIM" "" "" ${ARGN})
    if(ARG_NEEDS_MIM AND NOT mim_solvers_FOUND)
      message(STATUS "Skipping ${name}: mim_solvers not found")
      return()
    endif()
    add_executable(${name} ${source})
    target_link_libraries(${name} PRIVATE softrobot)
    if(ARG_NEEDS_MIM)
      target_link_libraries(${name} PRIVATE mim_solvers::mim_solvers)
    endif()
  endfunction()

  if(SOFTROBOT_BUILD_EXAMPLES)
    softrobot_program(inverted_pendulum examples/inverted_pendulum_fddp.cpp)
    softrobot_program(soft_link         examples/soft_link_fddp.cpp)
    softrobot_program(r_soft_link       examples/r_soft_link_fddp.cpp NEEDS_MIM)
    softrobot_program(cdm_fddp          examples/cdm_fddp.cpp)
    softrobot_program(sip_nmpc_minimal  examples/sip_nmpc_minimal.cpp)
  endif()

  if(SOFTROBOT_BUILD_EXPERIMENTS)
    softrobot_program(nominal_simulation      experiments/nominal_simulation.cpp)
    softrobot_program(disturbance_rejection   experiments/disturbance_rejection.cpp)
    softrobot_program(model_robustness        experiments/model_robustness.cpp)
    softrobot_program(solver_comparison       experiments/solver_comparison.cpp NEEDS_MIM)
    softrobot_program(ndof_computation_time   experiments/ndof_computation_time.cpp)
    softrobot_program(analytical_vs_numerical experiments/analytical_vs_numerical_derivatives.cpp)
  endif()
else()
  message(WARNING "Crocoddyl not found: building only the header-only utilities and their tests.")
endif()

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
if(SOFTROBOT_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
