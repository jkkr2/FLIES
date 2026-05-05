cmake_minimum_required(VERSION 3.10)
project(F_NURBS Fortran)

# Set Fortran standard
set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/modules)
set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -ffree-form -ffree-line-length-none")

# Compiler-specific flags
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
  set(CMAKE_Fortran_FLAGS_DEBUG "-g -fcheck=all -fimplicit-none -Wall -Wextra -Wrealloc-lhs")
  set(CMAKE_Fortran_FLAGS_RELEASE "-O2 -fopenmp")
endif()

# Create the F_NURBS library
set(F_NURBS_LIB_SOURCES
  F_NURBSlib/source/F_NURBS_precision.f90
  F_NURBSlib/source/F_NURBS_aux_check.f90
  F_NURBSlib/source/F_NURBS_aux_math.f90
  F_NURBSlib/source/F_NURBS_aux_solve.f90
  F_NURBSlib/source/F_NURBS_parameterize.f90
  F_NURBSlib/source/F_NURBS_core_basis_functions.f90
  F_NURBSlib/source/F_NURBS_core.f90
  F_NURBSlib/source/F_NURBS_core_fitting.f90
  F_NURBSlib/source/F_NURBS_export.f90
)

add_library(F_NURBSlib ${F_NURBS_LIB_SOURCES})
target_include_directories(F_NURBSlib PUBLIC ${CMAKE_Fortran_MODULE_DIRECTORY})

# Create the pyplot-fortran library
set(PYPLOT_SOURCES
  pyplot-fortran/src/pyplot_module.f90
)

add_library(pyplot ${PYPLOT_SOURCES})
target_include_directories(pyplot PUBLIC ${CMAKE_Fortran_MODULE_DIRECTORY})

# Create the driver executable
set(DRIVER_SOURCES
  F_NURBS_driver/source/F_NURBS_driver.f90
  F_NURBS_driver/source/F_NURBS_example_Bezier.f90
  F_NURBS_driver/source/F_NURBS_example_BSpline.f90
  F_NURBS_driver/source/F_NURBS_example_data.f90
  F_NURBS_driver/source/F_NURBS_plot_base_functions.f90
)

add_executable(F_NURBS_driver ${DRIVER_SOURCES})
target_link_libraries(F_NURBS_driver PRIVATE F_NURBSlib pyplot)
target_include_directories(F_NURBS_driver PRIVATE 
  ${CMAKE_Fortran_MODULE_DIRECTORY}
  ${CMAKE_BINARY_DIR}/modules
)

# Ensure proper build order
add_dependencies(F_NURBS_driver F_NURBSlib pyplot)

# Set output directories
set_target_properties(F_NURBS_driver PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)

# Optional: Install targets
install(TARGETS F_NURBSlib
  LIBRARY DESTINATION lib
  ARCHIVE DESTINATION lib
)

install(TARGETS F_NURBS_driver DESTINATION bin)

# Optional: Create a custom 'clean' target
if(UNIX)
  add_custom_target(distclean
    COMMAND ${CMAKE_COMMAND} -P ${CMAKE_BINARY_DIR}/cmake_uninstall.cmake
    COMMAND ${CMAKE_MAKE_PROGRAM} clean
  )
endif()
