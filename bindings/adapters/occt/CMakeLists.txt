find_package(OpenCASCADE REQUIRED)

add_library(setuav-kernel-occt STATIC occt.cpp)
add_library(setuav-kernel::occt ALIAS setuav-kernel-occt)
target_include_directories(setuav-kernel-occt PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_include_directories(setuav-kernel-occt SYSTEM PUBLIC ${OpenCASCADE_INCLUDE_DIR})
target_link_libraries(setuav-kernel-occt PUBLIC setuav-kernel::core TKernel TKMath TKG2d TKG3d
  TKGeomBase TKBRep TKGeomAlgo TKTopAlgo TKPrim TKShHealing)
