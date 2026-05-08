cmake_minimum_required(VERSION 3.20)
project(FLIES Fortran)

# Set Fortran standard
set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/modules)

# Compiler-specific flags
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
  set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -ffree-form -ffree-line-length-none")
  set(CMAKE_Fortran_FLAGS_DEBUG "-g -fcheck=all -fimplicit-none -Wall -Wextra -Wrealloc-lhs")
  set(CMAKE_Fortran_FLAGS_RELEASE "-O2 -fimplicit-none -Wrealloc-lhs -fopenmp")
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "IntelLLVM|Intel")
  set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -free")
  set(CMAKE_Fortran_FLAGS_DEBUG "-g -traceback -check all -implicitnone -warn all")
  set(CMAKE_Fortran_FLAGS_RELEASE "-O2 -implicitnone -qopenmp")
endif()

# Create the FLIES library
set(FLIES_SOURCES
  src/FLIES_precision.f90
  src/FLIES_aux_check.f90
  src/FLIES_aux_math.f90
  src/FLIES_aux_solve.f90
  src/FLIES_parameterize.f90
  src/FLIES_core_basis_functions.f90
  src/FLIES_core.f90
  src/FLIES_core_curve.f90
  src/FLIES_core_surface.f90
  src/FLIES_core_Bezier.f90
  src/FLIES_core_fitting.f90
  src/FLIES_export.f90
  src/FLIES_wrappers.f90
)

add_library(FLIES ${FLIES_SOURCES})
target_include_directories(FLIES PUBLIC ${CMAKE_Fortran_MODULE_DIRECTORY})

# Create the pyplot-fortran library
set(PYPLOT_SOURCES
  pyplot-fortran/src/pyplot_module.f90
)

add_library(pyplot ${PYPLOT_SOURCES})
target_include_directories(pyplot PUBLIC ${CMAKE_Fortran_MODULE_DIRECTORY})

# Create the driver executable
set(DRIVER_SOURCES
  examples/src/FLIES_driver.f90
  examples/src/plot_base_functions.f90
  examples/src/example_Bezier.f90
  examples/src/example_BSpline.f90
  examples/src/example_data.f90
)

add_executable(examples ${DRIVER_SOURCES})
target_link_libraries(examples PRIVATE FLIES pyplot)
target_include_directories(examples PRIVATE
  ${CMAKE_Fortran_MODULE_DIRECTORY}
  ${CMAKE_BINARY_DIR}/modules
)

# Ensure proper build order
add_dependencies(examples FLIES pyplot)

# Set output directories
set_target_properties(examples PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)

# Optional: Install targets
install(TARGETS FLIES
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
