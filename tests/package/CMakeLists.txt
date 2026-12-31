# A project of its own that uses the installed kernel.
cmake_minimum_required(VERSION 3.24)
project(setuav-kernel-package-test LANGUAGES CXX)

find_package(setuav-kernel 0.1 REQUIRED)

add_executable(uses_kernel main.cpp)
target_link_libraries(uses_kernel PRIVATE setuav-kernel::airframe)

enable_testing()
add_test(NAME uses_kernel COMMAND uses_kernel)
