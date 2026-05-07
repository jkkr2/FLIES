cmake_minimum_required(VERSION 3.10)
project(SNIFF Fortran)

# Set Fortran standard
set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/modules)
set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -ffree-form -ffree-line-length-none")

# Compiler-specific flags
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
  set(CMAKE_Fortran_FLAGS_DEBUG "-g -fcheck=all -fimplicit-none -Wall -Wextra -Wrealloc-lhs")
  set(CMAKE_Fortran_FLAGS_RELEASE "-O2 -fimplicit-none -Wrealloc-lhs -fopenmp")
endif()

# Create the F_NURBS library
set(SNIFF_SOURCES
  src/SNIFF_precision.f90
  src/SNIFF_aux_check.f90
  src/SNIFF_aux_math.f90
  src/SNIFF_aux_solve.f90
  src/SNIFF_parameterize.f90
  src/SNIFF_core_basis_functions.f90
  src/SNIFF_core.f90
  src/SNIFF_core_fitting.f90
  src/SNIFF_export.f90
)

add_library(SNIFF ${SNIFF_SOURCES})
target_include_directories(SNIFF PUBLIC ${CMAKE_Fortran_MODULE_DIRECTORY})

# Create the pyplot-fortran library
set(PYPLOT_SOURCES
  pyplot-fortran/src/pyplot_module.f90
)

add_library(pyplot ${PYPLOT_SOURCES})
target_include_directories(pyplot PUBLIC ${CMAKE_Fortran_MODULE_DIRECTORY})

# Create the driver executable
set(DRIVER_SOURCES
  examples/src/SNIFF_driver.f90
  examples/src/plot_base_functions.f90
  examples/src/example_Bezier.f90
  examples/src/example_BSpline.f90
  examples/src/example_data.f90
)

add_executable(examples ${DRIVER_SOURCES})
target_link_libraries(examples PRIVATE SNIFF pyplot)
target_include_directories(examples PRIVATE 
  ${CMAKE_Fortran_MODULE_DIRECTORY}
  ${CMAKE_BINARY_DIR}/modules
)

# Ensure proper build order
add_dependencies(examples SNIFF pyplot)

# Set output directories
set_target_properties(examples PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)

# Optional: Install targets
install(TARGETS SNIFF
  LIBRARY DESTINATION lib
  ARCHIVE DESTINATION lib
)

install(TARGETS examples DESTINATION bin)

# Optional: Create a custom 'clean' target
if(UNIX)
  add_custom_target(distclean
    COMMAND ${CMAKE_COMMAND} -P ${CMAKE_BINARY_DIR}/cmake_uninstall.cmake
    COMMAND ${CMAKE_MAKE_PROGRAM} clean
  )
endif()
