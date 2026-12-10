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
  src/FLIES_core_inters_cp.f90
  src/FLIES_core_inters_cs.f90
  src/FLIES_core_inters_sp.f90
  src/FLIES_core_inters_sp_old.f90
  src/FLIES_core_inters_ss.f90
  src/FLIES_curve_refinement.f90
  src/FLIES_loft_curves.f90
  src/FLIES_export.f90
)

add_library(FLIES ${FLIES_SOURCES})
target_include_directories(FLIES PUBLIC
  $<BUILD_INTERFACE:${CMAKE_Fortran_MODULE_DIRECTORY}>
  $<INSTALL_INTERFACE:include>
)

# Link LAPACK / MKL depending on compiler
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
  find_package(LAPACK)
  if(LAPACK_FOUND)
    target_link_libraries(FLIES PUBLIC ${LAPACK_LIBRARIES})
  elseif(WIN32)
    set(OPENBLAS_ROOT "$ENV{OPENBLAS_ROOT}")
    if(OPENBLAS_ROOT)
      find_library(OPENBLAS_LIBRARY
        NAMES openblas libopenblas
        PATHS
          "${OPENBLAS_ROOT}/lib"
          "${OPENBLAS_ROOT}/bin"
        NO_DEFAULT_PATH
      )
      if(OPENBLAS_LIBRARY)
        target_link_libraries(FLIES PUBLIC ${OPENBLAS_LIBRARY})
        message(STATUS "LAPACK not found via CMake; linking FLIES against OpenBLAS from OPENBLAS_ROOT")
      else()
        message(WARNING "LAPACK not found and OpenBLAS library was not found under OPENBLAS_ROOT; linking without LAPACK")
      endif()
    else()
      message(WARNING "LAPACK not found and OPENBLAS_ROOT is not set; linking without LAPACK")
    endif()
  else()
    message(WARNING "LAPACK not found; linking without LAPACK")
  endif()
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "IntelLLVM|Intel" AND WIN32)
  # Use MKL via CMake's built-in FindMKL / MKL CMake config (oneAPI 2021+)
  find_package(MKL CONFIG REQUIRED)
  target_link_libraries(FLIES PUBLIC MKL::MKL)
  message(STATUS "Linking FLIES against MKL (Intel oneAPI, Windows)")
endif()

# Fetch pyplot-fortran; use a local checkout with -DFETCHCONTENT_SOURCE_DIR_PYPLOT_FORTRAN=<path>
include(FetchContent)
FetchContent_Declare(pyplot_fortran
  GIT_REPOSITORY https://github.com/jacobwilliams/pyplot-fortran.git
  GIT_TAG        3.8.0
  GIT_SHALLOW    TRUE
  SOURCE_SUBDIR  _no_cmake  # upstream has no CMake build; only download
)
FetchContent_MakeAvailable(pyplot_fortran)

# Create the pyplot-fortran library
add_library(pyplot ${pyplot_fortran_SOURCE_DIR}/src/pyplot_module.F90)
target_include_directories(pyplot PUBLIC ${CMAKE_Fortran_MODULE_DIRECTORY})

# Create per-example executables (link against FLIES and pyplot)
# Helper modules needed by examples
set(EXAMPLE_HELPERS
  examples/src/example_data.f90
  examples/src/plot_base_functions.f90
)

add_library(example_helpers ${EXAMPLE_HELPERS})
target_include_directories(example_helpers PUBLIC ${CMAKE_Fortran_MODULE_DIRECTORY})
target_link_libraries(example_helpers PUBLIC FLIES pyplot)

# Create standalone example_Bezier executable
add_executable(example_Bezier
  examples/src/example_Bezier.f90
)
target_link_libraries(example_Bezier PRIVATE example_helpers)
add_dependencies(example_Bezier example_helpers)
set_target_properties(example_Bezier PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_Bezier DESTINATION bin)

# Create standalone example_BSpline executable
add_executable(example_BSpline
  examples/src/example_BSpline.f90
)
target_link_libraries(example_BSpline PRIVATE example_helpers)
add_dependencies(example_BSpline example_helpers)
set_target_properties(example_BSpline PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_BSpline DESTINATION bin)

# Create standalone example_BSpline_minimal executable (library only)
add_executable(example_BSpline_minimal
  examples/src/example_BSpline_minimal.f90
)
target_link_libraries(example_BSpline_minimal PRIVATE FLIES)
set_target_properties(example_BSpline_minimal PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_BSpline_minimal DESTINATION bin)

# Create standalone example_surface executable
add_executable(example_surface
  examples/src/example_surface.f90
)
target_link_libraries(example_surface PRIVATE example_helpers)
add_dependencies(example_surface example_helpers)
set_target_properties(example_surface PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_surface DESTINATION bin)

# Create standalone example_cs_intersection executable
add_executable(example_cs_intersection
  examples/src/example_cs_intersection.f90
)
target_link_libraries(example_cs_intersection PRIVATE example_helpers)
add_dependencies(example_cs_intersection example_helpers)
set_target_properties(example_cs_intersection PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_cs_intersection DESTINATION bin)

# Create standalone example_loft_surface executable
add_executable(example_loft_surface
  examples/src/example_loft_surface.f90
)
target_link_libraries(example_loft_surface PRIVATE example_helpers)
add_dependencies(example_loft_surface example_helpers)
set_target_properties(example_loft_surface PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_loft_surface DESTINATION bin)

# Create standalone example_sp_intersection executable
add_executable(example_sp_intersection
  examples/src/example_sp_intersection.f90
)
target_link_libraries(example_sp_intersection PRIVATE example_helpers)
add_dependencies(example_sp_intersection example_helpers)
set_target_properties(example_sp_intersection PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_sp_intersection DESTINATION bin)

# Create standalone example_ss_intersection executable
add_executable(example_ss_intersection
  examples/src/example_ss_intersection.f90
)
target_link_libraries(example_ss_intersection PRIVATE example_helpers)
add_dependencies(example_ss_intersection example_helpers)
set_target_properties(example_ss_intersection PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_ss_intersection DESTINATION bin)

# Create standalone example_cp_intersection executable
add_executable(example_cp_intersection
  examples/src/example_cp_intersection.f90
)
target_link_libraries(example_cp_intersection PRIVATE example_helpers)
add_dependencies(example_cp_intersection example_helpers)
set_target_properties(example_cp_intersection PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_cp_intersection DESTINATION bin)

# Create standalone example_offset_on_surface executable
add_executable(example_offset_on_surface
  examples/src/example_offset_on_surface.f90
)
target_link_libraries(example_offset_on_surface PRIVATE example_helpers)
add_dependencies(example_offset_on_surface example_helpers)
set_target_properties(example_offset_on_surface PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_offset_on_surface DESTINATION bin)

# Create standalone example_offset_on_surface_from_plane executable
add_executable(example_offset_on_surface_from_plane
  examples/src/example_offset_on_surface_from_plane.f90
)
target_link_libraries(example_offset_on_surface_from_plane PRIVATE example_helpers)
add_dependencies(example_offset_on_surface_from_plane example_helpers)
set_target_properties(example_offset_on_surface_from_plane PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_offset_on_surface_from_plane DESTINATION bin)

# Create standalone example_extend_curve executable
add_executable(example_extend_curve
  examples/src/example_extend_curve.f90
)
target_link_libraries(example_extend_curve PRIVATE example_helpers)
add_dependencies(example_extend_curve example_helpers)
set_target_properties(example_extend_curve PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
install(TARGETS example_extend_curve DESTINATION bin)

# Optional: Install FLIES library
install(TARGETS FLIES
  LIBRARY DESTINATION lib
  ARCHIVE DESTINATION lib
)
install(DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY}/
  DESTINATION include
  FILES_MATCHING PATTERN "flies_*.mod"
)
