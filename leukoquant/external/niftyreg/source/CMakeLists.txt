cmake_minimum_required(VERSION 3.18)
#-----------------------------------------------------------------------------
project(NiftyReg)
#-----------------------------------------------------------------------------
# Set C++ standard version
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED TRUE)
#-----------------------------------------------------------------------------
if(APPLE)
  set(CMAKE_MACOSX_RPATH "${CMAKE_INSTALL_PREFIX}/lib")
endif(APPLE)
#-----------------------------------------------------------------------------
# The dynamic loader resolves each object's dependencies through that object's own search
# path and expands the token below to the object's directory, so one relocatable setting
# lets executables in bin/ reach ../lib and libraries in lib/ reach their siblings. Windows
# looks DLLs up in the executable's directory instead.
if(NOT WIN32)
  if(APPLE)
    set(NR_RPATH_ORIGIN "@loader_path")
  else()
    set(NR_RPATH_ORIGIN "$ORIGIN")
  endif()
  set(CMAKE_INSTALL_RPATH "${NR_RPATH_ORIGIN};${NR_RPATH_ORIGIN}/../lib")
endif()
#-----------------------------------------------------------------------------
if(${CMAKE_SOURCE_DIR} STREQUAL ${CMAKE_BINARY_DIR})
  message("In-source builds not allowed by NiftyReg police.")
  message("Please create a new directory (called a build directory) and run CMake from there.")
  message(FATAL_ERROR "You may need to remove CMakeCache.txt and CMakeFiles.")
endif(${CMAKE_SOURCE_DIR} STREQUAL ${CMAKE_BINARY_DIR})
#-----------------------------------------------------------------------------
# [leukoquant patch] Upstream derives NR_VERSION from `git describe --tags`
# run inside this directory. This vendored copy is a plain file tree with no
# .git of its own (nesting one inside leukoquant's own git repo would be a
# submodule-shaped mess), so that command falls through to the outer repo's
# history instead -- no NiftyReg tags there, breaking WRITE_BASIC_PACKAGE_
# VERSION_FILE()'s VERSION requirement further down, which also needs a
# proper dotted-numeric string (COMPATIBILITY SameMajorVersion parses major.
# minor.patch), not an arbitrary git hash. Hardcode a placeholder instead of
# depending on git tags being present; source commit for reference: ff64b664.
set(NR_VERSION "0.0.0")
add_definitions(-DNR_VERSION="${NR_VERSION}")
message(STATUS "NiftyReg version: ${NR_VERSION}")
#-----------------------------------------------------------------------------
if(MSVC)
  set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} /D_CRT_SECURE_NO_WARNINGS /D_CRT_NONSTDC_NO_WARNINGS")
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /D_CRT_SECURE_NO_WARNINGS /D_CRT_NONSTDC_NO_WARNINGS")
  set(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG} /bigobj")
  set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} /bigobj")
endif(MSVC)
if(WIN32)
  add_definitions(-DNOMINMAX)
endif(WIN32)
#-----------------------------------------------------------------------------
# Silence GCC's informational -Wpsabi note about the std::pair<double,double>
# parameter-passing ABI change in GCC 10.1, emitted by the vendored RNifti header.
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -Wno-psabi")
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wno-psabi")
endif()
#-----------------------------------------------------------------------------
if(NOT ${CMAKE_SYSTEM_NAME} MATCHES "Windows")
  add_definitions(-fPIC)
endif(NOT ${CMAKE_SYSTEM_NAME} MATCHES "Windows")
#-----------------------------------------------------------------------------
option(BUILD_ALL_DEP "All the dependencies are build" OFF)
option(BUILD_SHARED_LIBS "Build the libraries as shared" OFF)
option(USE_OPENMP "To use OpenMP for multi-CPU processing" ON)
# SSE is an x86-only instruction set, so default it off on other architectures (e.g. ARM/aarch64)
if(CMAKE_SYSTEM_PROCESSOR MATCHES "(^|[^a-zA-Z])([xX]86|[xX]86_64|[aA][mM][dD]64|i[3-6]86)$")
  set(NR_SSE_DEFAULT ON)
else()
  set(NR_SSE_DEFAULT OFF)
endif()
option(USE_SSE "To enable SSE computation in some case" ${NR_SSE_DEFAULT})
#-----------------------------------------------------------------------------
option(USE_NRRD "To use the NRRD file format" OFF)
mark_as_advanced(USE_NRRD)
#-----------------------------------------------------------------------------
if(WIN32)
  set(BUILD_ALL_DEP ON CACHE BOOL "All the dependencies are built" FORCE)
endif(WIN32)
#-----------------------------------------------------------------------------
# All dependencies are built to create the 3DSlicer package
if(BUILD_NR_SLICER_EXT)
  set(BUILD_ALL_DEP ON)
  mark_as_advanced(FORCE BUILD_ALL_DEP)
else(BUILD_NR_SLICER_EXT)
  mark_as_advanced(CLEAR BUILD_ALL_DEP)
endif(BUILD_NR_SLICER_EXT)
#-----------------------------------------------------------------------------
# Z library
# Try first to find the z library on the system and build it from the sources if it can not be found
if(NOT BUILD_ALL_DEP)
  find_package(ZLIB)
  if(ZLIB_FOUND)
    include_directories(SYSTEM ${ZLIB_INCLUDE_DIR})
    message(STATUS "Found zlib - the z library will not be built")
  else(ZLIB_FOUND)
    include_directories(SYSTEM ${CMAKE_SOURCE_DIR}/reg-io/zlib)
    message(STATUS "zlib not found - the z library will be built")
  endif(ZLIB_FOUND)
else(NOT BUILD_ALL_DEP)
  include_directories(SYSTEM ${CMAKE_SOURCE_DIR}/reg-io/zlib)
endif(NOT BUILD_ALL_DEP)
#-----------------------------------------------------------------------------
# Try to find the png library and header on the system
if(NOT BUILD_ALL_DEP)
  # PNG support - First try to find the PNG library on the system and build it if it is not found
  # I did not use the FindPNG.cmake here as the zlib is also included into the project
  if(CYGWIN)
    if(NOT BUILD_SHARED_LIBS)
      set(PNG_DEFINITIONS -DPNG_STATIC)
    endif(NOT BUILD_SHARED_LIBS)
  endif(CYGWIN)
  set(PNG_NAMES ${PNG_NAMES} png libpng png15 libpng15 png15d libpng15d png14 libpng14 png14d libpng14d png12 libpng12 png12d libpng12d)
  find_library(PNG_LIBRARY NAMES ${PNG_NAMES})
  find_path(PNG_INCLUDE_DIR png.h
    /usr/local/include/libpng
    /sw/include
  )
  # If the png library and header can not be found, it is build from the sources
  if(NOT PNG_LIBRARY OR NOT PNG_INCLUDE_DIR)
    message(STATUS "libpng not found - the png library will be built")
    set(PNG_INCLUDE_DIR ${CMAKE_SOURCE_DIR}/reg-io/png/lpng)
    set(PNG_LIBRARY png)
    set(BUILD_INTERNAL_PNG true)
  else(NOT PNG_LIBRARY OR NOT PNG_INCLUDE_DIR)
    message(STATUS "Found libpng - the png library will not be built")
    set(BUILD_INTERNAL_PNG false)
  endif(NOT PNG_LIBRARY OR NOT PNG_INCLUDE_DIR)
else(NOT BUILD_ALL_DEP)
  set(PNG_INCLUDE_DIR ${CMAKE_SOURCE_DIR}/reg-io/png/lpng)
  set(PNG_LIBRARY png)
endif(NOT BUILD_ALL_DEP)
include_directories(SYSTEM ${PNG_INCLUDE_DIR})
include_directories(SYSTEM ${CMAKE_SOURCE_DIR}/reg-io/png)
#-----------------------------------------------------------------------------
include_directories(${CMAKE_BINARY_DIR})
include_directories(${CMAKE_SOURCE_DIR}/reg-io)
include_directories(${CMAKE_SOURCE_DIR}/reg-lib)
include_directories(${CMAKE_SOURCE_DIR}/reg-lib/cpu)
include_directories(SYSTEM ${CMAKE_SOURCE_DIR}/third-party)
#-----------------------------------------------------------------------------
if(USE_SSE AND NOT NR_SSE_DEFAULT)
  # SSE is not available on this architecture (e.g. ARM/aarch64) - force it off
  message(STATUS "SSE is not supported on ${CMAKE_SYSTEM_PROCESSOR}, forcing USE_SSE to OFF")
  set(USE_SSE OFF CACHE BOOL "To enable SSE computation in some case" FORCE)
endif()
if(USE_SSE)
  if(NOT MSVC)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -msse3")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -msse3")
  endif(NOT MSVC)
  add_definitions(-DUSE_SSE)
endif(USE_SSE)
#-----------------------------------------------------------------------------
if(USE_OPENMP)
  find_package(OpenMP)
  if(NOT OPENMP_FOUND)
    set(USE_OPENMP OFF CACHE BOOL "To use OpenMP for multi-CPU processing" FORCE)
    message(WARNING "OpenMP does not appear to be supported by your compiler, forcing USE_OPENMP to OFF")
  else(NOT OPENMP_FOUND)
    message(STATUS "Found OpenMP")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
    if (OpenMP_C_INCLUDE_DIRS)
      include_directories(SYSTEM ${OpenMP_C_INCLUDE_DIRS})
    endif(OpenMP_C_INCLUDE_DIRS)
    if (OpenMP_CXX_INCLUDE_DIRS)
      include_directories(SYSTEM ${OpenMP_CXX_INCLUDE_DIRS})
    endif(OpenMP_CXX_INCLUDE_DIRS)
    link_libraries(${OpenMP_CXX_LIBRARIES})
  endif(NOT OPENMP_FOUND)
endif(USE_OPENMP)
#-----------------------------------------------------------------------------
if(BUILD_SHARED_LIBS)
  set(NIFTYREG_LIBRARY_TYPE SHARED)
  set(CMAKE_POSITION_INDEPENDENT_CODE ON)
else(BUILD_SHARED_LIBS)
  set(NIFTYREG_LIBRARY_TYPE STATIC)
endif(BUILD_SHARED_LIBS)
#-----------------------------------------------------------------------------
add_subdirectory(reg-io)
add_subdirectory(reg-lib)
add_subdirectory(reg-apps)
add_subdirectory(cmake)
#-----------------------------------------------------------------------------
