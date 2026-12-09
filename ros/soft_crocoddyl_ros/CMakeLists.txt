cmake_minimum_required(VERSION 3.0.2)
project(soft_crocoddyl_ros)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(catkin REQUIRED COMPONENTS
  roscpp
  std_msgs
  sensor_msgs
  geometry_msgs
  message_generation
)

if(DEFINED ENV{CONDA_PREFIX})
  set(CMAKE_PREFIX_PATH $ENV{CONDA_PREFIX} ${CMAKE_PREFIX_PATH})
endif()

find_package(crocoddyl REQUIRED)
find_package(Eigen3 REQUIRED)
find_package(Boost REQUIRED)

# The soft-robot models are shared with the standalone C++ project in <repo>/cpp.
# Resolve symlinks first so this also works when the package is symlinked into a workspace.
get_filename_component(_pkg_dir "${CMAKE_CURRENT_SOURCE_DIR}" REALPATH)
set(SOFTROBOT_CPP_DIR "${_pkg_dir}/../../cpp" CACHE PATH "Path to the repository's cpp/ folder")
get_filename_component(SOFTROBOT_CPP_DIR "${SOFTROBOT_CPP_DIR}" ABSOLUTE)
if(NOT EXISTS "${SOFTROBOT_CPP_DIR}/include/softrobot/action_model_r_soft_link.hpp")
  message(FATAL_ERROR "Shared models not found in ${SOFTROBOT_CPP_DIR}. "
                      "Build this package from a full clone of the repository or set -DSOFTROBOT_CPP_DIR.")
endif()

add_service_files(
  FILES
  NMPCControl.srv
)

generate_messages(
  DEPENDENCIES
  std_msgs
)

catkin_package(
  INCLUDE_DIRS include ${SOFTROBOT_CPP_DIR}/include
  LIBRARIES ${PROJECT_NAME}
  CATKIN_DEPENDS roscpp std_msgs sensor_msgs geometry_msgs message_runtime
  DEPENDS crocoddyl
)

include_directories(
  include
  ${SOFTROBOT_CPP_DIR}/include
  ${catkin_INCLUDE_DIRS}
  ${EIGEN3_INCLUDE_DIRS}
  ${Boost_INCLUDE_DIRS}
)

# Soft-robot action models (same sources as the standalone C++ library)
add_library(${PROJECT_NAME}
  ${SOFTROBOT_CPP_DIR}/src/action_model_inverted_pendulum.cpp
  ${SOFTROBOT_CPP_DIR}/src/action_model_soft_link.cpp
  ${SOFTROBOT_CPP_DIR}/src/action_model_r_soft_link.cpp
)
target_link_libraries(${PROJECT_NAME}
  ${catkin_LIBRARIES}
  crocoddyl::crocoddyl
  ${Boost_LIBRARIES}
)
set_target_properties(${PROJECT_NAME} PROPERTIES POSITION_INDEPENDENT_CODE ON)

# ROS nodes
foreach(node nmpc_controller_node rsoft_link_simulator_node)
  add_executable(${node} src/${node}.cpp)
  add_dependencies(${node} ${${PROJECT_NAME}_EXPORTED_TARGETS} ${catkin_EXPORTED_TARGETS})
  target_link_libraries(${node} ${PROJECT_NAME} ${catkin_LIBRARIES} crocoddyl::crocoddyl)
endforeach()

install(TARGETS ${PROJECT_NAME} nmpc_controller_node rsoft_link_simulator_node
  ARCHIVE DESTINATION ${CATKIN_PACKAGE_LIB_DESTINATION}
  LIBRARY DESTINATION ${CATKIN_PACKAGE_LIB_DESTINATION}
  RUNTIME DESTINATION ${CATKIN_PACKAGE_BIN_DESTINATION}
)

install(DIRECTORY include/${PROJECT_NAME}/
  DESTINATION ${CATKIN_PACKAGE_INCLUDE_DESTINATION}
  FILES_MATCHING PATTERN "*.hpp"
)

install(DIRECTORY ${SOFTROBOT_CPP_DIR}/include/softrobot/
  DESTINATION ${CATKIN_GLOBAL_INCLUDE_DESTINATION}/softrobot
  FILES_MATCHING PATTERN "*.hpp" PATTERN "*.hxx"
)

install(DIRECTORY scripts/
  DESTINATION ${CATKIN_PACKAGE_BIN_DESTINATION}
  USE_SOURCE_PERMISSIONS
)
