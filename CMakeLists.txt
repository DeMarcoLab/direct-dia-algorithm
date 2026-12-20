cmake_minimum_required(VERSION 3.16)
project(fastdia VERSION 0.0.1 LANGUAGES C CXX)

# Portable by default: C++17, no required third-party libraries, OpenMP if the
# compiler has it (falls back to single-threaded), no -march=native unless asked.
option(FASTDIA_OPENMP "Use OpenMP for multithreading if available" ON)
option(FASTDIA_AVX2 "Build for x86-64 CPUs with AVX2 (2013 on), without FMA so results match the portable build" OFF)
option(FASTDIA_NATIVE "Optimise for the build machine's CPU (-march=native); binary is not portable" OFF)
option(FASTDIA_TESTS "Build the test suite" ON)
option(FASTDIA_WERROR "Treat compiler warnings as errors (CI)" OFF)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Vendored miniz (MIT) for zlib-compressed mzML arrays: no system zlib needed.
add_library(fastdia_miniz STATIC third_party/miniz/miniz.c)
target_include_directories(fastdia_miniz PUBLIC third_party/miniz)
target_compile_definitions(fastdia_miniz PUBLIC MINIZ_NO_ARCHIVE_APIS MINIZ_NO_STDIO MINIZ_NO_TIME MINIZ_NO_ZLIB_COMPATIBLE_NAMES)
set_target_properties(fastdia_miniz PROPERTIES POSITION_INDEPENDENT_CODE ON)

add_library(fastdia_core STATIC
  src/library.cpp
  src/apd.cpp
  src/mzml.cpp
  src/library_io.cpp
  src/scout.cpp
  src/run.cpp
  src/run_index.cpp
  src/selection.cpp
  src/scoring.cpp
  src/detection.cpp
  src/ext_features.cpp
  src/fdr.cpp
  src/gbt.cpp
  src/protein_fdr.cpp
  src/pipeline.cpp
  src/experiments.cpp
  src/synthetic.cpp
  src/qc_model.cpp
  src/qc.cpp)
target_include_directories(fastdia_core PUBLIC include)
target_link_libraries(fastdia_core PRIVATE fastdia_miniz)

if(MSVC)
  target_compile_options(fastdia_core PRIVATE /W4 /permissive- /EHsc)
  # _CRT_SECURE_NO_WARNINGS: getenv/fopen are used as in standard C++ (developer switches, dumps)
  target_compile_definitions(fastdia_core PUBLIC _USE_MATH_DEFINES NOMINMAX _CRT_SECURE_NO_WARNINGS)
else()
  # -Wno-unknown-pragmas: OpenMP pragmas are expected to be ignored in builds without OpenMP
  target_compile_options(fastdia_core PRIVATE -Wall -Wextra -Wno-unknown-pragmas)
endif()
if(NOT MSVC)
  # Lets the compiler vectorise the branch-free exp/erf of the AlphaPeptDeep inference; no value changes.
  set_source_files_properties(src/apd.cpp PROPERTIES COMPILE_OPTIONS "-fno-trapping-math")
endif()
if(FASTDIA_WERROR)
  target_compile_options(fastdia_core PRIVATE $<IF:$<CXX_COMPILER_ID:MSVC>,/WX,-Werror>)
endif()

if(FASTDIA_OPENMP)
  # Apple's compiler has no OpenMP runtime. Find Homebrew's or conda's libomp without
  # asking the user for -DOpenMP_ROOT (an explicit OpenMP_ROOT still wins).
  if(APPLE AND NOT OpenMP_ROOT AND NOT DEFINED ENV{OpenMP_ROOT})
    foreach(_omp_prefix "$ENV{CONDA_PREFIX}" /opt/homebrew/opt/libomp /usr/local/opt/libomp)
      if(_omp_prefix AND EXISTS "${_omp_prefix}/include/omp.h")
        set(OpenMP_ROOT "${_omp_prefix}")
        message(STATUS "fastdia: looking for OpenMP in ${_omp_prefix}")
        break()
      endif()
    endforeach()
  endif()
  find_package(OpenMP)
  if(OpenMP_CXX_FOUND)
    if(MSVC)
      # MSVC's default OpenMP 2.0 lacks 64-bit loop counters; the LLVM runtime has them.
      target_compile_options(fastdia_core PUBLIC /openmp:llvm)
    else()
      target_link_libraries(fastdia_core PUBLIC OpenMP::OpenMP_CXX)
    endif()
    message(STATUS "fastdia: OpenMP enabled")
  else()
    message(STATUS "fastdia: OpenMP not found, building single-threaded")
  endif()
endif()

if(FASTDIA_AVX2 AND NOT MSVC)
  target_compile_options(fastdia_core PUBLIC -mavx2 -mno-fma)
endif()

if(FASTDIA_NATIVE AND NOT MSVC)
  target_compile_options(fastdia_core PUBLIC -march=native)
endif()

add_executable(fastdia app/main.cpp)
target_link_libraries(fastdia PRIVATE fastdia_core)
# The command line and the tests get the same warnings as the engine (GCC/Clang; MSVC checks the engine only).
if(NOT MSVC)
  target_compile_options(fastdia PRIVATE -Wall -Wextra -Wno-unknown-pragmas $<$<BOOL:${FASTDIA_WERROR}>:-Werror>)
endif()

if(FASTDIA_TESTS)
  enable_testing()
  add_executable(fastdia_tests tests/test_main.cpp tests/test_library.cpp tests/test_kernels.cpp
                               tests/test_pipeline.cpp tests/test_mzml.cpp tests/test_scout.cpp tests/test_library_io.cpp
                               tests/test_protein_fdr.cpp
                               tests/test_ms1_mlp.cpp tests/test_qc.cpp tests/test_apd.cpp)
  target_link_libraries(fastdia_tests PRIVATE fastdia_core)
  if(NOT MSVC)
    target_compile_options(fastdia_tests PRIVATE -Wall -Wextra -Wno-unknown-pragmas $<$<BOOL:${FASTDIA_WERROR}>:-Werror>)
  endif()
  add_test(NAME fastdia_tests COMMAND fastdia_tests)
endif()

install(TARGETS fastdia RUNTIME DESTINATION bin)
