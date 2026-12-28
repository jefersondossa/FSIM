

add_executable(cantilever_3d_beam cantilever_3d_beam.cpp)
target_link_libraries(cantilever_3d_beam PRIVATE fsarl_library ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})

add_executable(windAroundBuilding windAroundBuilding.cpp)
# set_property(TARGET windAroundBuilding PROPERTY LINKER_LANGUAGE Fortran)
target_link_libraries(windAroundBuilding PRIVATE fsarl_library Eigen3::Eigen ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})

# add_executable(cantilever_2d_beam cantilever_2d_beam.cpp)
# target_link_libraries(cantilever_2d_beam PRIVATE fsarl_library Eigen3::Eigen ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})

# add_executable(eso_cantilever_3d_beam eso_cantilever_3d_beam.cpp)
# target_link_libraries(eso_cantilever_3d_beam PRIVATE fsarl_library ESO ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})

# add_executable(eso_cantilever_2d_beam eso_cantilever_2d_beam.cpp)
# target_link_libraries(eso_cantilever_2d_beam PRIVATE fsarl_library ESO ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})

add_executable(mixed mixed.cpp)
target_link_libraries(mixed PRIVATE fsarl_library ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})

add_executable(mefg mefgGlobalLocal.cpp)
target_link_libraries(mefg PRIVATE fsarl_library ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})

add_executable(mefg_test mefgGlobalLocal_test.cpp)
target_link_libraries(mefg_test PRIVATE fsarl_library ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})

add_executable(mixedGL MixedGlobalLocal.cpp)
target_link_libraries(mixedGL PRIVATE fsarl_library ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})

add_executable(mixedGL_test MixedGlobalLocal_test.cpp)
target_link_libraries(mixedGL_test PRIVATE fsarl_library ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})

add_executable(poisson poisson.cpp)
target_link_libraries(poisson PRIVATE fsarl_library ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})

add_executable(mixedChapaL mixedChapaL.cpp)
target_link_libraries(mixedChapaL PRIVATE fsarl_library ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})

add_executable(mef mef.cpp)
target_link_libraries(mef PRIVATE fsarl_library ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})

add_executable(elastSmooth elastSmooth.cpp)
target_link_libraries(elastSmooth PRIVATE fsarl_library ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})

add_executable(chapaQuad mixedChapaQuadrada.cpp)
target_link_libraries(chapaQuad PRIVATE fsarl_library ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})

add_executable(mixedViga mixedViga.cpp)
target_link_libraries(mixedViga PRIVATE fsarl_library ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})

add_executable(chapaLConv ChapaLConvergence.cpp)
target_compile_definitions(chapaLConv PRIVATE CHAPAL_GEO_DIR="${CMAKE_CURRENT_SOURCE_DIR}/ChapaL")
target_link_libraries(chapaLConv PRIVATE fsarl_library ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})

add_executable(bubbleConv BubbleConvergence.cpp)
target_compile_definitions(bubbleConv PRIVATE BUBBLE_GEO_DIR="${CMAKE_CURRENT_SOURCE_DIR}/Bubble")
target_link_libraries(bubbleConv PRIVATE fsarl_library ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})

add_executable(arlequin1D Arlequin1D.cpp)
target_link_libraries(arlequin1D PRIVATE fsarl_library ${PETSC_KSP_LIB} ${PETSC_LIBRARIES} ${MPI_LIBRARIES} ${METIS_LIBRARIES} ${HDF5_LIBRARIES})
