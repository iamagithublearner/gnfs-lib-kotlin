cmake_minimum_required(VERSION 3.22.1)
project(gnfs LANGUAGES C CXX)

include(ExternalProject)

set(GMP_VERSION 6.3.0)
set(GMP_SOURCE_URL "https://gmplib.org/download/gmp/gmp-${GMP_VERSION}.tar.xz" CACHE STRING "GNU GMP source archive")
set(GMP_INSTALL_DIR "${CMAKE_CURRENT_BINARY_DIR}/gmp-install")
file(MAKE_DIRECTORY "${GMP_INSTALL_DIR}/include")

if(ANDROID_ABI STREQUAL "arm64-v8a")
    set(GMP_HOST "aarch64-linux-android")
elseif(ANDROID_ABI STREQUAL "armeabi-v7a")
    set(GMP_HOST "arm-linux-androideabi")
elseif(ANDROID_ABI STREQUAL "x86")
    set(GMP_HOST "i686-linux-android")
elseif(ANDROID_ABI STREQUAL "x86_64")
    set(GMP_HOST "x86_64-linux-android")
else()
    message(FATAL_ERROR "Unsupported Android ABI: ${ANDROID_ABI}")
endif()

find_program(GMP_MAKE_EXECUTABLE NAMES gmake make REQUIRED)

set(GMP_CC "${CMAKE_C_COMPILER} --target=${CMAKE_C_COMPILER_TARGET} --sysroot=${CMAKE_SYSROOT}")
set(GMP_CFLAGS "-fPIC ${CMAKE_C_FLAGS} ${CMAKE_C_FLAGS_${CMAKE_BUILD_TYPE}}")

ExternalProject_Add(gmp_external
    URL "${GMP_SOURCE_URL}"
    URL_HASH SHA256=a3c2b80201b89e68616f4ad30bc66aee4927c3ce50e33929ca819d5c43538898
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    CONFIGURE_COMMAND
        ${CMAKE_COMMAND} -E env
        "CC=${GMP_CC}"
        "AR=${CMAKE_AR}"
        "RANLIB=${CMAKE_RANLIB}"
        "CFLAGS=${GMP_CFLAGS}"
        <SOURCE_DIR>/configure
        --host=${GMP_HOST}
        --prefix=${GMP_INSTALL_DIR}
        --enable-shared
        --disable-static
        --disable-cxx
        --with-pic
    BUILD_COMMAND ${GMP_MAKE_EXECUTABLE} -j2
    INSTALL_COMMAND ${GMP_MAKE_EXECUTABLE} install
    BUILD_BYPRODUCTS "${GMP_INSTALL_DIR}/lib/libgmp.so"
)

add_library(gmp SHARED IMPORTED GLOBAL)
set_target_properties(gmp PROPERTIES
    IMPORTED_LOCATION "${GMP_INSTALL_DIR}/lib/libgmp.so"
    INTERFACE_INCLUDE_DIRECTORIES "${GMP_INSTALL_DIR}/include"
)

add_library(gnfs SHARED gnfs_jni.cpp)
target_compile_features(gnfs PRIVATE cxx_std_20)
target_sources(gnfs PRIVATE big_integer.cpp polynomial.cpp finite_field.cpp factor_base.cpp relation_sieve.cpp relation_filter.cpp linear_algebra.cpp square_root.cpp factorization.cpp)
target_link_libraries(gnfs PRIVATE gmp)
add_dependencies(gnfs gmp_external)
