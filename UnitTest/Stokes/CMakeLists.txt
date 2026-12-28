# Stokes and Navier-Stokes convergence tests, 2D and 3D:
#   testStokes:       stable mixed formulation (MixedStokes, Taylor-Hood elements) and PSPG
#                     stabilized formulation (Stokes, equal order elements)
#   testNavierStokes: stable mixed formulation (MixedNavierStokes, Taylor-Hood elements) and
#                     SUPG/PSPG/LSIC stabilized formulation (NavierStokes, equal order elements)
# The meshes are generated with gmsh from placa.geo and cubo.geo. The common setup is in
# StokesTestTools.h and the convergence helpers come from UnitTest/Poisson/PoissonConvergenceTools.h.
find_program(GMSH_EXECUTABLE gmsh)
if (GMSH_EXECUTABLE)
  foreach(test testStokes testNavierStokes)
    add_unit_test(${test} ${test}.cpp)
    target_include_directories(${test} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../Poisson)
    target_compile_definitions(${test} PRIVATE
      GMSH_EXECUTABLE="${GMSH_EXECUTABLE}"
      POISSON_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
      POISSON_MESH_DIR="${CMAKE_CURRENT_BINARY_DIR}")
  endforeach()
else()
  message(WARNING "gmsh not found: testStokes and testNavierStokes will not be built")
endif()
