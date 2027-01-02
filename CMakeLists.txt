cmake_minimum_required(VERSION 3.24)
project(setuav-kernel VERSION 0.2.4 LANGUAGES CXX)

option(SETUAV_KERNEL_TESTS "Build the C++ tests" OFF)
option(SETUAV_KERNEL_PYTHON "Build the Python module" OFF)
option(SETUAV_KERNEL_OCCT "Build the adapter to OpenCASCADE" OFF)
option(SETUAV_KERNEL_SANITIZE "Look for errors in memory and undefined behavior at run time" OFF)
option(SETUAV_KERNEL_INSTALL "Install the libraries for find_package" ${PROJECT_IS_TOP_LEVEL})

include(GNUInstallDirs)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_CXX_VISIBILITY_PRESET hidden)
set(CMAKE_VISIBILITY_INLINES_HIDDEN ON)

if(MSVC)
  add_compile_options(/utf-8)
endif()

if(SETUAV_KERNEL_SANITIZE)
  add_compile_options(-fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer)
  add_link_options(-fsanitize=address,undefined)
endif()

add_library(setuav-kernel-core STATIC
  src/core/basis.cpp
  src/core/cast.cpp
  src/core/contract.cpp
  src/core/curve.cpp
  src/core/fit.cpp
  src/core/hull.cpp
  src/core/json.cpp
  src/core/line.cpp
  src/core/mesh.cpp
  src/core/rolling.cpp
  src/core/section.cpp
  src/core/surface.cpp)
add_library(setuav-kernel::core ALIAS setuav-kernel-core)
target_include_directories(setuav-kernel-core PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_compile_features(setuav-kernel-core PUBLIC cxx_std_20)

add_library(setuav-kernel-airframe STATIC
  src/airframe/airfoil.cpp
  src/airframe/blended_body.cpp
  src/airframe/body.cpp
  src/airframe/carried.cpp
  src/airframe/course.cpp
  src/airframe/ending.cpp
  src/airframe/evened.cpp
  src/airframe/host.cpp
  src/airframe/lines_body.cpp
  src/airframe/outline.cpp
  src/airframe/skin.cpp
  src/airframe/tangent_root.cpp
  src/airframe/tip.cpp
  src/airframe/turns.cpp
  src/airframe/wing.cpp)
add_library(setuav-kernel::airframe ALIAS setuav-kernel-airframe)
target_link_libraries(setuav-kernel-airframe PUBLIC setuav-kernel::core)

foreach(library setuav-kernel-core setuav-kernel-airframe)
  if(MSVC)
    target_compile_options(${library} PRIVATE /W4)
  else()
    # It throws nothing: what fails says so in its result.
    target_compile_options(${library} PRIVATE -Wall -Wextra -Wpedantic -Wshadow -fno-exceptions)
  endif()
endforeach()

if(SETUAV_KERNEL_INSTALL)
  include(CMakePackageConfigHelpers)
  set(package ${CMAKE_INSTALL_LIBDIR}/cmake/setuav-kernel)
  set_target_properties(setuav-kernel-core PROPERTIES EXPORT_NAME core)
  set_target_properties(setuav-kernel-airframe PROPERTIES EXPORT_NAME airframe)
  install(TARGETS setuav-kernel-core setuav-kernel-airframe EXPORT setuav-kernel)
  install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
  install(EXPORT setuav-kernel
    FILE setuav-kernel-config.cmake
    NAMESPACE setuav-kernel::
    DESTINATION ${package})
  # Before 1.0 a new minor version may change what is there.
  write_basic_package_version_file(setuav-kernel-config-version.cmake
    COMPATIBILITY SameMinorVersion)
  install(FILES ${CMAKE_CURRENT_BINARY_DIR}/setuav-kernel-config-version.cmake
    DESTINATION ${package})
endif()

if(SETUAV_KERNEL_OCCT)
  add_subdirectory(bindings/adapters/occt)
endif()

if(SETUAV_KERNEL_TESTS)
  enable_testing()
  add_subdirectory(tests/cpp)
endif()

if(SETUAV_KERNEL_PYTHON)
  add_subdirectory(bindings/python)
endif()
