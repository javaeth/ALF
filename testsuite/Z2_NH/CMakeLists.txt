set(prog_dir "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog")
foreach(name test_dense test_geometry test_cycles model_sampling_test history_driver)
  add_executable(${name} ${name}.F90)
  target_include_directories(${name} PRIVATE ${prog_dir} ${prog_dir}/../Libraries/Modules)
  target_compile_options(${name} PRIVATE ${FLAG_LIST})
  target_link_libraries(${name} PRIVATE
    ${prog_dir}/Z2_NH_sampling_mod.o ${prog_dir}/Z2_NH_model_mod.o
    ${prog_dir}/Dense_projector_mod.o ${prog_dir}/Predefined_Latt_mod.o
    ${prog_dir}/control_mod.o ${LIB_LIST})
  if(NOT name STREQUAL "history_driver")
    add_test(NAME Z2_NH_${name} COMMAND ${name})
  endif()
endforeach()
if(NOT "${FLAG_LIST}" MATCHES "-D(MPI|TEMPERING|PARALLEL_PARAMS|HDF5)")
  find_package(Python3 COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    add_test(NAME Z2_NH_smoke COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/smoke.py)
  endif()
endif()
