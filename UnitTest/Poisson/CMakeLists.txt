enable_testing()

add_library(test_Poisson STATIC testPoisson.cpp)

if (APPLE)
  target_compile_definitions(test_Poisson PUBLIC MACOSX)
endif()

target_link_libraries(test_Poisson PUBLIC fsarl_library Catch2::Catch2 Eigen3::Eigen)

# 1D tests (meshes stored in this folder)
add_unit_test(testPoisson1D testPoisson.cpp)

# 2D and 3D convergence tests: the meshes are generated with gmsh from placa.geo and cubo.geo
find_program(GMSH_EXECUTABLE gmsh)
if (GMSH_EXECUTABLE)
  add_unit_test(testPoisson2D testPoisson2D.cpp)
  add_unit_test(testPoisson3D testPoisson3D.cpp)
  foreach(target testPoisson2D testPoisson3D)
    target_compile_definitions(${target} PRIVATE
      GMSH_EXECUTABLE="${GMSH_EXECUTABLE}"
      POISSON_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
      POISSON_MESH_DIR="${CMAKE_CURRENT_BINARY_DIR}")
  endforeach()
else()
  message(WARNING "gmsh not found: testPoisson2D and testPoisson3D will not be built")
endif()
