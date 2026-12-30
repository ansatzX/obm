cmake_minimum_required(VERSION 3.20)
project(obm LANGUAGES C)

include(GNUInstallDirs)
include(CTest)
find_package(Python3 3.11 REQUIRED COMPONENTS Interpreter)
set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}")

option(OBM_WITH_LIBCINT "Link an external libcint" OFF)
option(OBM_FETCH_LIBCINT "Allow downloading libcint if not installed" OFF)
option(OBM_ENABLE_SANITIZERS "Include the sanitizer executable in the default build" OFF)
option(OBM_NATIVE "Optimize for the build machine" ON)

# An LP64 BLAS must provide both CBLAS and LAPACK.
find_library(OPENBLAS_LIBRARY NAMES openblas)
if(OPENBLAS_LIBRARY)
  set(blas "${OPENBLAS_LIBRARY}")
else()
  execute_process(COMMAND "${Python3_EXECUTABLE}" -c
    "from pathlib import Path; import scipy; print(next((Path(scipy.__file__).parent.parent/'scipy.libs').glob('libscipy_openblas-*.so'), ''))"
    OUTPUT_VARIABLE blas OUTPUT_STRIP_TRAILING_WHITESPACE)
  if(NOT EXISTS "${blas}")
    message(FATAL_ERROR "Install LP64 OpenBLAS or a SciPy wheel with LP64 OpenBLAS")
  endif()
  get_filename_component(blas_dir "${blas}" DIRECTORY)
  foreach(symbol dpotrf_ dsygst_ dtrsm_ dsygvd_ dgemm_ dgesv_ dsyev_ dsyevd_ dsyevr_ dgesvd_ cblas_dgemm)
    list(APPEND blas_defs "${symbol}=scipy_${symbol}")
  endforeach()
endif()
message(STATUS "OBM BLAS/LAPACK: ${blas}")

function(obm_configure target)
  target_compile_options(${target} PRIVATE -O3 -Wall -Wextra -ffp-contract=off
    -fno-math-errno $<$<BOOL:${OBM_NATIVE}>:-march=native>)
  target_compile_definitions(${target} PRIVATE ${blas_defs})
  target_include_directories(${target} PRIVATE include src src/upper)
  target_link_options(${target} PRIVATE -Wl,-z,defs)
  target_link_libraries(${target} PRIVATE "${blas}" m)
  if(blas_dir)
    set_target_properties(${target} PROPERTIES BUILD_RPATH "${blas_dir}"
      INSTALL_RPATH "${blas_dir}")
    # SciPy wheels also ship indirect dependencies next to OpenBLAS.
    target_link_options(${target} PRIVATE -Wl,--disable-new-dtags)
  endif()
endfunction()

file(GLOB lower CONFIGURE_DEPENDS src/lower/*.c)
# GCC 16.2 -O3 on Zen 4 produced asymmetric mixed Fock derivatives.
# Keep loop vectorization and limit the SLP workaround to this translation unit.
if(CMAKE_C_COMPILER_ID STREQUAL "GNU" AND CMAKE_C_COMPILER_VERSION VERSION_GREATER_EQUAL 16 AND CMAKE_C_COMPILER_VERSION VERSION_LESS 17)
  set_property(SOURCE src/lower/mixed.c APPEND PROPERTY COMPILE_OPTIONS -fno-tree-slp-vectorize)
endif()
file(GLOB upper CONFIGURE_DEPENDS src/upper/*.c)
set_source_files_properties(src/upper/obm_sp.c PROPERTIES COMPILE_OPTIONS -ffast-math)
add_library(gxtb SHARED ${lower})
add_library(obm SHARED ${upper})
foreach(target gxtb obm)
  obm_configure(${target})
  target_include_directories(${target} PUBLIC
    "$<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>"
    "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>")
  add_library(obm::${target} ALIAS ${target})
endforeach()

target_link_libraries(obm PRIVATE gxtb)
set_property(TARGET obm APPEND PROPERTY INSTALL_RPATH "$ORIGIN")
install(FILES params/obm1.toml DESTINATION "${CMAKE_INSTALL_DATADIR}/obm/params")
if(OBM_WITH_LIBCINT)
  find_package(cint QUIET CONFIG)
  if(NOT TARGET cint::cint AND NOT TARGET cint)
    find_library(CINT_LIBRARY NAMES cint)
    if(NOT CINT_LIBRARY AND OBM_FETCH_LIBCINT)
      include(FetchContent)
      FetchContent_Declare(libcint GIT_REPOSITORY https://github.com/sunqm/libcint.git
        GIT_TAG v6.1.2 GIT_SHALLOW TRUE)
      FetchContent_MakeAvailable(libcint)
    endif()
  endif()
  if(TARGET cint::cint)
    target_link_libraries(obm PRIVATE cint::cint)
  elseif(TARGET cint)
    target_link_libraries(obm PRIVATE cint)
  elseif(CINT_LIBRARY)
    target_link_libraries(obm PRIVATE "${CINT_LIBRARY}")
  else()
    message(FATAL_ERROR "Install libcint, set CINT_LIBRARY or enable OBM_FETCH_LIBCINT")
  endif()
endif()

install(TARGETS gxtb obm EXPORT obmTargets LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}")
install(FILES include/libgxtb.h include/obm.h DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
install(DIRECTORY obm DESTINATION "${CMAKE_INSTALL_LIBDIR}" FILES_MATCHING PATTERN "*.py"
  PATTERN "__pycache__" EXCLUDE)
install(EXPORT obmTargets NAMESPACE obm:: DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/obm")
install(FILES cmake/obmConfig.cmake DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/obm")

set(test_env OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
  PYTHONDONTWRITEBYTECODE=1 "PYTHONPATH=${PROJECT_SOURCE_DIR}" "OBM_LIB_DIR=${CMAKE_BINARY_DIR}")
if(BUILD_TESTING)
  add_library(physical SHARED tests/physical.c)
  set_target_properties(physical PROPERTIES PREFIX "")
  obm_configure(physical)
  target_link_libraries(physical PRIVATE gxtb)
  set(fastdiff_args formaldehyde_0 ethylene_0 out aziridine)
  foreach(test regression residual checkfast fastdiff tuning pairing shells srobm)
    add_test(NAME ${test} COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/${test}.py"
      ${${test}_args})
    set_tests_properties(${test} PROPERTIES ENVIRONMENT "${test_env}"
      WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}")
  endforeach()
  foreach(case minimum primitive_zero formaldehyde_0 ethylene_0 aziridine out benzene_pert)
    add_test(NAME hessian_${case} COMMAND "${Python3_EXECUTABLE}"
      "${PROJECT_SOURCE_DIR}/tests/hessian.py" ${case})
    set_tests_properties(hessian_${case} PROPERTIES ENVIRONMENT "${test_env}"
      WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}" TIMEOUT 3600)
  endforeach()
endif()

# mrsan.c includes mr.c directly.
list(REMOVE_ITEM upper "${PROJECT_SOURCE_DIR}/src/upper/mr.c")
add_executable(obm_sanitize tests/mrsan.c ${lower} ${upper})
if(NOT OBM_ENABLE_SANITIZERS)
  set_target_properties(obm_sanitize PROPERTIES EXCLUDE_FROM_ALL TRUE)
endif()
obm_configure(obm_sanitize)
# The sanitizer driver uses assert for its input reads and checked calls.
target_compile_options(obm_sanitize PRIVATE -UNDEBUG -O1 -g1 -fsanitize=address,leak,undefined
  -fno-sanitize-recover=all -fno-omit-frame-pointer)
target_link_options(obm_sanitize PRIVATE -no-pie -fsanitize=address,leak,undefined)
add_custom_target(sanitize
  COMMAND "${CMAKE_COMMAND}" -E env ${test_env} ASAN_OPTIONS=detect_leaks=1:quarantine_size_mb=16
    "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/sanitize.py"
  WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}" DEPENDS obm_sanitize obm gxtb VERBATIM)

add_custom_command(OUTPUT defaults.inc
  COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tools/parameters.py"
    "${PROJECT_SOURCE_DIR}/params/obm1.toml" "${CMAKE_BINARY_DIR}/defaults.inc"
  DEPENDS tools/parameters.py params/obm1.toml VERBATIM)
add_custom_target(obm_defaults DEPENDS defaults.inc)
foreach(target gxtb obm_sanitize)
  add_dependencies(${target} obm_defaults)
  target_include_directories(${target} PRIVATE "${CMAKE_BINARY_DIR}")
  target_link_libraries(${target} PRIVATE ${CMAKE_DL_LIBS})
endforeach()

# An out-of-tree build reads source edits without embedding the checkout path
# in the installed library. This private link is never installed.
if(NOT PROJECT_SOURCE_DIR STREQUAL CMAKE_BINARY_DIR)
  file(CREATE_LINK "${PROJECT_SOURCE_DIR}/params" "${CMAKE_BINARY_DIR}/obm-source-params" SYMBOLIC)
endif()
file(RELATIVE_PATH param_dir "${CMAKE_INSTALL_FULL_LIBDIR}" "${CMAKE_INSTALL_FULL_DATADIR}/obm/params")
foreach(target gxtb obm_sanitize)
  target_compile_definitions(${target} PRIVATE OBM_PARAM_DIR="${param_dir}")
endforeach()
