find_package(Python 3.12 REQUIRED COMPONENTS Interpreter Development.Module ${SKBUILD_SABI_COMPONENT})
find_package(nanobind CONFIG REQUIRED)

nanobind_add_module(_kernel STABLE_ABI NB_STATIC module.cpp)
target_link_libraries(_kernel PRIVATE setuav-kernel::airframe)
target_compile_definitions(_kernel PRIVATE KERNEL_VERSION="${PROJECT_VERSION}")
nanobind_add_stub(_kernel_stub
  MODULE _kernel
  OUTPUT _kernel.pyi
  PYTHON_PATH $<TARGET_FILE_DIR:_kernel>
  DEPENDS _kernel)

install(TARGETS _kernel LIBRARY DESTINATION setuav_kernel)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/_kernel.pyi DESTINATION setuav_kernel)
