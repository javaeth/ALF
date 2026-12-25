set(prog_dir "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog")
list(REMOVE_ITEM FLAG_LIST "-ffast-math")
add_executable(test_Z2_bond test_bond.F90)
target_include_directories(test_Z2_bond PRIVATE ${prog_dir})
target_compile_options(test_Z2_bond PRIVATE ${FLAG_LIST})
target_link_libraries(test_Z2_bond PRIVATE
  ${prog_dir}/Z2_bond_mod.o ${prog_dir}/Dense_projector_mod.o ${LIB_LIST})
add_test(NAME Z2_bond COMMAND test_Z2_bond)
add_executable(test_Z2_measure test_measure.F90)
target_include_directories(test_Z2_measure PRIVATE ${prog_dir} ${prog_dir}/../Libraries/Modules)
target_compile_options(test_Z2_measure PRIVATE ${FLAG_LIST})
target_link_libraries(test_Z2_measure PRIVATE
  ${prog_dir}/Z2_observables_mod.o ${prog_dir}/observables_mod.o
  ${prog_dir}/Z2_NH_sampling_mod.o ${prog_dir}/Z2_NH_split_mod.o ${prog_dir}/Z2_NH_model_mod.o
  ${prog_dir}/Z2_bond_mod.o ${prog_dir}/Dense_projector_mod.o
  ${prog_dir}/Predefined_Latt_mod.o ${prog_dir}/control_mod.o ${LIB_LIST})
add_test(NAME Z2_measure COMMAND test_Z2_measure)
if(NOT "${FLAG_LIST}" MATCHES "-D(MPI|TEMPERING|PARALLEL_PARAMS|HDF5)")
  find_package(Python3 COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    add_test(NAME Z2_threads COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/threads.py)
    add_test(NAME Z2_smoke COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/smoke.py)
  endif()
endif()
