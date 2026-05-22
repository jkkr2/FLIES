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
  if(WIN32)
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} /free")
    set(CMAKE_Fortran_FLAGS_DEBUG "/debug:full /traceback /check:all /implicitnone /warn:all")
    set(CMAKE_Fortran_FLAGS_RELEASE "/O2 /implicitnone /Qopenmp")
  else()
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -free")
    set(CMAKE_Fortran_FLAGS_DEBUG "-g -traceback -check all -implicitnone -warn all")
    set(CMAKE_Fortran_FLAGS_RELEASE "-O2 -implicitnone -qopenmp")
  endif()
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
  src/FLIES_core_wrappers.f90
  src/FLIES_core_intersection.f90
  src/FLIES_blend_curves.f90
  src/FLIES_curve_refinement.f90
  src/FLIES_skin_curves.f90
  src/FLIES_export.f90
)

add_library(FLIES ${FLIES_SOURCES})
target_include_directories(FLIES PUBLIC ${CMAKE_Fortran_MODULE_DIRECTORY})

# Create the pyplot-fortran library
set(PYPLOT_SOURCES
  pyplot-fortran/src/pyplot_module.f90
)

add_library(pyplot ${PYPLOT_SOURCES})
target_include_directories(pyplot PUBLIC ${CMAKE_Fortran_MODULE_DIRECTORY})

# Create per-example executables (link against FLIES and pyplot)
# Helper modules needed by examples
set(EXAMPLE_HELPERS
  examples/src/example_data.f90
  examples/src/plot_base_functions.f90
)

# Create standalone example_Bezier executable
add_executable(example_Bezier 
  examples/src/example_Bezier.f90 
  ${EXAMPLE_HELPERS}
)
target_link_libraries(example_Bezier PRIVATE FLIES pyplot)
add_dependencies(example_Bezier FLIES pyplot)
set_target_properties(example_Bezier PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_Bezier DESTINATION bin)

# Create standalone example_BSpline executable
add_executable(example_BSpline 
  examples/src/example_BSpline.f90 
  ${EXAMPLE_HELPERS}
)
target_link_libraries(example_BSpline PRIVATE FLIES pyplot)
add_dependencies(example_BSpline FLIES pyplot)
set_target_properties(example_BSpline PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_BSpline DESTINATION bin)

# Create standalone example_surface executable
add_executable(example_surface 
  examples/src/example_surface.f90 
  ${EXAMPLE_HELPERS}
)
target_link_libraries(example_surface PRIVATE FLIES pyplot)
add_dependencies(example_surface FLIES pyplot)
set_target_properties(example_surface PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_surface DESTINATION bin)

# Create standalone example_intersection executable
add_executable(example_intersection 
  examples/src/example_intersection.f90 
  ${EXAMPLE_HELPERS}
)
target_link_libraries(example_intersection PRIVATE FLIES pyplot)
add_dependencies(example_intersection FLIES pyplot)
set_target_properties(example_intersection PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_intersection DESTINATION bin)

# Create standalone example_blend_curve executable
add_executable(example_blend_curve 
  examples/src/example_blend_curve.f90 
  ${EXAMPLE_HELPERS}
)
target_link_libraries(example_blend_curve PRIVATE FLIES pyplot)
add_dependencies(example_blend_curve FLIES pyplot)
set_target_properties(example_blend_curve PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_blend_curve DESTINATION bin)

# Create standalone example_cs_intersection executable
add_executable(example_cs_intersection 
  examples/src/example_cs_intersection.f90 
  ${EXAMPLE_HELPERS}
)
target_link_libraries(example_cs_intersection PRIVATE FLIES pyplot)
add_dependencies(example_cs_intersection FLIES pyplot)
set_target_properties(example_cs_intersection PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_cs_intersection DESTINATION bin)

# Create standalone example_skin_surface executable
add_executable(example_skin_surface
  examples/src/example_skin_surface.f90
  ${EXAMPLE_HELPERS}
)
target_link_libraries(example_skin_surface PRIVATE FLIES pyplot)
add_dependencies(example_skin_surface FLIES pyplot)
set_target_properties(example_skin_surface PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_skin_surface DESTINATION bin)

# Optional: Install FLIES library
install(TARGETS FLIES
  LIBRARY DESTINATION lib
  ARCHIVE DESTINATION lib
)

# Optional: Create a custom 'clean' target
if(UNIX)
  add_custom_target(distclean
    COMMAND ${CMAKE_COMMAND} -P ${CMAKE_BINARY_DIR}/cmake_uninstall.cmake
    COMMAND ${CMAKE_MAKE_PROGRAM} clean
  )
endif()
