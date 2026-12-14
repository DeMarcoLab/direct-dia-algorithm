cmake_minimum_required(VERSION 3.16)
project(fastdia VERSION 0.0.1 LANGUAGES C CXX)

# Portable by default: C++17, no required third-party libraries, OpenMP if the
# compiler has it (falls back to single-threaded), no -march=native unless asked.
option(FASTDIA_OPENMP "Use OpenMP for multithreading if available" ON)
option(FASTDIA_NATIVE "Optimise for the build machine's CPU (-march=native); binary is not portable" OFF)
option(FASTDIA_TESTS "Build the test suite" ON)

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
  src/mzml.cpp
  src/library_io.cpp
  src/scout.cpp
  src/run.cpp
  src/run_index.cpp
  src/selection.cpp
  src/scoring.cpp
  src/fdr.cpp
  src/pipeline.cpp
  src/synthetic.cpp)
target_include_directories(fastdia_core PUBLIC include)
target_link_libraries(fastdia_core PRIVATE fastdia_miniz)

if(MSVC)
  target_compile_options(fastdia_core PRIVATE /W4 /permissive- /EHsc)
  target_compile_definitions(fastdia_core PUBLIC _USE_MATH_DEFINES NOMINMAX)
else()
  # -Wno-unknown-pragmas: OpenMP pragmas are expected to be ignored in builds without OpenMP
  target_compile_options(fastdia_core PRIVATE -Wall -Wextra -Wno-unknown-pragmas)
endif()

if(FASTDIA_OPENMP)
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

if(FASTDIA_NATIVE AND NOT MSVC)
  target_compile_options(fastdia_core PUBLIC -march=native)
endif()

add_executable(fastdia app/main.cpp)
target_link_libraries(fastdia PRIVATE fastdia_core)

if(FASTDIA_TESTS)
  enable_testing()
  add_executable(fastdia_tests tests/test_main.cpp tests/test_library.cpp tests/test_kernels.cpp
                               tests/test_pipeline.cpp tests/test_mzml.cpp tests/test_scout.cpp tests/test_library_io.cpp)
  target_link_libraries(fastdia_tests PRIVATE fastdia_core)
  add_test(NAME fastdia_tests COMMAND fastdia_tests)
endif()

install(TARGETS fastdia RUNTIME DESTINATION bin)
