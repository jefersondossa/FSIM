# Stokes convergence tests: stable mixed formulation (MixedStokes, Taylor-Hood elements) and
# PSPG stabilized formulation (Stokes, equal order elements), 2D and 3D, in a single target.
# The meshes are generated with gmsh from placa.geo and cubo.geo, which define the physical
# point 15 where the pressure is pinned. The convergence helpers come from
# UnitTest/Poisson/PoissonConvergenceTools.h.
find_program(GMSH_EXECUTABLE gmsh)
if (GMSH_EXECUTABLE)
  add_unit_test(testStokes testStokes.cpp)
  target_include_directories(testStokes PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../Poisson)
  target_compile_definitions(testStokes PRIVATE
    GMSH_EXECUTABLE="${GMSH_EXECUTABLE}"
    POISSON_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
    POISSON_MESH_DIR="${CMAKE_CURRENT_BINARY_DIR}")
else()
  message(WARNING "gmsh not found: testStokes will not be built")
endif()
