cmake_minimum_required(VERSION 3.24)
project(setuav-kernel VERSION 0.1.0 LANGUAGES CXX)

option(SETUAV_KERNEL_TESTS "Build the C++ tests" OFF)
option(SETUAV_KERNEL_PYTHON "Build the Python module" OFF)
option(SETUAV_KERNEL_SANITIZE "Look for errors in memory and undefined behavior at run time" OFF)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_CXX_VISIBILITY_PRESET hidden)
set(CMAKE_VISIBILITY_INLINES_HIDDEN ON)

if(SETUAV_KERNEL_SANITIZE)
  add_compile_options(-fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer)
  add_link_options(-fsanitize=address,undefined)
endif()

add_library(setuav_core STATIC
  src/core/basis.cpp
  src/core/contract.cpp
  src/core/curve.cpp
  src/core/fit.cpp
  src/core/json.cpp
  src/core/line.cpp
  src/core/mesh.cpp
  src/core/surface.cpp)
add_library(setuav::core ALIAS setuav_core)
target_include_directories(setuav_core PUBLIC include)
target_compile_features(setuav_core PUBLIC cxx_std_20)
if(MSVC)
  target_compile_options(setuav_core PRIVATE /W4)
else()
  # It throws nothing: what fails says so in its result.
  target_compile_options(setuav_core PRIVATE -Wall -Wextra -Wpedantic -Wshadow -fno-exceptions)
endif()

if(SETUAV_KERNEL_TESTS)
  enable_testing()
  add_subdirectory(tests/cpp)
endif()

if(SETUAV_KERNEL_PYTHON)
  add_subdirectory(bindings/python)
endif()
