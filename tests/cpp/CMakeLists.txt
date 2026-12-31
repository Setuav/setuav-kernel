include(FetchContent)
FetchContent_Declare(Catch2
  URL https://github.com/catchorg/Catch2/archive/refs/tags/v3.16.1.tar.gz
  URL_HASH SHA256=d16bd1b8b2364918bd472cb216394acb93bde6784890df0d91bccfb3f28d777d
  SYSTEM)
FetchContent_MakeAvailable(Catch2)

add_executable(core_tests
  basis_test.cpp
  cast_test.cpp
  contract_test.cpp
  curve_test.cpp
  fit_test.cpp
  json_test.cpp
  line_test.cpp
  mesh_test.cpp
  rolling_test.cpp
  section_test.cpp
  surface_test.cpp)
# The JSON reader is no part of the public headers.
target_include_directories(core_tests PRIVATE ${PROJECT_SOURCE_DIR}/src/core)
target_link_libraries(core_tests PRIVATE setuav-kernel::core Catch2::Catch2WithMain)

add_executable(airframe_tests
  blended_body_test.cpp
  body_test.cpp
  joint_test.cpp
  lines_body_test.cpp
  tangent_root_test.cpp
  wing_test.cpp)
target_include_directories(airframe_tests PRIVATE ${PROJECT_SOURCE_DIR}/src/core)
target_link_libraries(airframe_tests PRIVATE setuav-kernel::airframe Catch2::Catch2WithMain)

list(APPEND CMAKE_MODULE_PATH ${Catch2_SOURCE_DIR}/extras)
include(Catch)
catch_discover_tests(core_tests)
catch_discover_tests(airframe_tests)
