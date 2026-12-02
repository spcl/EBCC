cmake_minimum_required(VERSION 3.18)
project(h5z_ebcc)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

if(MSVC)
  set(CMAKE_C_FLAGS_RELEASE "/O2")
  set(CMAKE_CXX_FLAGS_RELEASE "/O2")
  set(CMAKE_C_FLAGS_DEBUG "/Od /Zi /DDEBUG")
  set(CMAKE_CXX_FLAGS_DEBUG "/Od /Zi")
else()
  set(CMAKE_C_FLAGS_RELEASE "-O3")
  set(CMAKE_CXX_FLAGS_RELEASE "-O3")
  set(CMAKE_C_FLAGS_DEBUG "-g -O2 -DDEBUG")
  set(CMAKE_CXX_FLAGS_DEBUG "-g -O2")
endif()
set(BUILD_THIRDPARTY True)

option(ENABLE_PERF "Enable Linux perf event collection around compression" OFF)

set(CMAKE_POSITION_INDEPENDENT_CODE True)

if(WIN32)
  # OpenJPEG exposes only the "openjp2" target on Windows; force a static build
  # so EBCC can link it without pulling in the shared variant.
  set(BUILD_SHARED_LIBS OFF CACHE BOOL "Build shared libraries" FORCE)
  set(BUILD_STATIC_LIBS ON CACHE BOOL "Build static libraries" FORCE)

  # zstd builds both shared and static variants by default; disable the shared
  # target on Windows to avoid unnecessary shared-library build failures.
  set(ZSTD_BUILD_SHARED OFF CACHE BOOL "Build zstd shared libraries" FORCE)
  set(ZSTD_BUILD_STATIC ON CACHE BOOL "Build zstd static libraries" FORCE)
  set(OPENJPEG_LINK_TARGET openjp2)
else()
  set(OPENJPEG_LINK_TARGET openjp2_static)
endif()

# Independent encoder ablations. Decoding always supports both representations.
option(EBCC_SAMPLE_RESIDUAL "Use sparse sample corrections instead of CDF 5/3 residuals" OFF)
option(EBCC_FIXED_QUANTIZATION "Use nearest coefficient quantization and retain every coding pass" OFF)

set(EBCC_SOURCES ebcc_codec.c ebcc_encode.c ebcc_decode.c ebcc_decode_legacy.c ebcc_fill.c ebcc_base.c ebcc_residual.c ebcc_wavelet.c ebcc_mct.c spiht/spiht_re.c log/log.c)

add_library(h5z_ebcc SHARED h5z_ebcc.c ${EBCC_SOURCES})
option(EBCC_HDF5_ENHANCED "Validate tile dimensions and read dataset fill values using the host HDF5 library" OFF)
if(EBCC_HDF5_ENHANCED)
  # Restrict only the HDF5 lookup. The codec dependencies still use static libraries.
  function(ebcc_find_shared_hdf5)
    if(WIN32)
      # The plugin's dllimport declarations require an import library at link time.
      list(REMOVE_ITEM CMAKE_FIND_LIBRARY_SUFFIXES ".a")
    else()
      set(CMAKE_FIND_LIBRARY_SUFFIXES "${CMAKE_SHARED_LIBRARY_SUFFIX}")
    endif()
    find_library(EBCC_HDF5_LIBRARY NAMES hdf5 hdf5_serial
      HINTS ${HDF5_ROOT} ENV HDF5_ROOT PATH_SUFFIXES lib lib64
      DOC "Host HDF5 shared C library (import library on Windows)" REQUIRED)
  endfunction()
  ebcc_find_shared_hdf5()
  # A cached or explicitly supplied path bypasses find_library's suffix search.
  if(EBCC_HDF5_LIBRARY MATCHES "\\.a$" AND NOT (WIN32 AND EBCC_HDF5_LIBRARY MATCHES "\\.dll\\.a$"))
    message(FATAL_ERROR "EBCC_HDF5_ENHANCED requires the shared HDF5 library. EBCC_HDF5_LIBRARY points to a static archive: ${EBCC_HDF5_LIBRARY}")
  endif()
  target_sources(h5z_ebcc PRIVATE h5z_ebcc_enhanced.c)
  target_compile_definitions(h5z_ebcc PRIVATE EBCC_HDF5_ENHANCED)
  target_link_libraries(h5z_ebcc PRIVATE "${EBCC_HDF5_LIBRARY}")
endif()
set_property(TARGET h5z_ebcc PROPERTY INTERPROCEDURAL_OPTIMIZATION TRUE)
if(WIN32)
  target_compile_definitions(h5z_ebcc PRIVATE EBCC_DLL_EXPORTS)
endif()

# Add static EBCC library for Rust bindings
add_library(ebcc STATIC ${EBCC_SOURCES})
foreach(_target h5z_ebcc ebcc)
  target_compile_definitions(${_target} PRIVATE
    EBCC_SAMPLE_RESIDUAL=$<BOOL:${EBCC_SAMPLE_RESIDUAL}>
    EBCC_FIXED_QUANTIZATION=$<BOOL:${EBCC_FIXED_QUANTIZATION}>)
endforeach()


option(ZSTD_BUILD_PROGRAMS "" OFF)
option(BUILD_CODEC "Build OPENJPEG CLI APPS" OFF)
add_subdirectory(zstd/build/cmake zstd)
add_subdirectory(openjpeg)
include(cmake/OpenJPEGHook.cmake)

include_directories(
  ${EBCC_OPENJPEG_INCLUDE_DIR}
  ${CMAKE_CURRENT_SOURCE_DIR}/zstd/lib
  ${CMAKE_CURRENT_SOURCE_DIR}/zstd/build/cmake/lib
  ${CMAKE_CURRENT_BINARY_DIR}/openjpeg/src/lib/openjp2
  ${CMAKE_CURRENT_SOURCE_DIR}/spiht
  ${CMAKE_CURRENT_SOURCE_DIR}/log
)

target_link_libraries(h5z_ebcc PRIVATE libzstd_static ${OPENJPEG_LINK_TARGET})
target_link_libraries(ebcc PRIVATE libzstd_static ${OPENJPEG_LINK_TARGET})

if(ENABLE_PERF)
    target_compile_definitions(h5z_ebcc PRIVATE ENABLE_PERF)
    target_compile_definitions(ebcc PRIVATE ENABLE_PERF)
endif()

install(
    TARGETS h5z_ebcc ebcc
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib
)
