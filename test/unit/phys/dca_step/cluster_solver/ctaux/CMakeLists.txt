# test/unit/phys/dca_step/cluster_solver/ctaux

add_subdirectory(accumulator/tp)
add_subdirectory(structs)
add_subdirectory(walker)

dca_add_gtest(ctaux_cluster_solver_test
  FAST
  MPI MPI_NUMPROC 4
  INCLUDE_DIRS ${DCA_INCLUDE_DIRS};${PROJECT_SOURCE_DIR}
  LIBS FFTW::Double ${DCA_LIBS} ${DCA_GPU_LIBS} ${DCA_KERNEL_LIBS})
