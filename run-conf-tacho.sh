rm -rf C*

USE_OPENMP=OFF
USE_PTHREADS=OFF
BUILD_TYPE=RELEASE

export TRILINOS_DIR=/home/acerjan/Software/trilinos/Trilinos
export INSTALL_DIR=/home/acerjan/Software/trilinos/install

LAPACK_LIB="/usr/lib/x86_64-linux-gnu/lapack/liblapack.so"
BLAS_LIB="/usr/lib/x86_64-linux-gnu/blas/libblas.so.3"
MATLAB_INC=/usr/local/MATLAB/R2024b

SUPERLUDIST=/home/acerjan/Software/superlu_dist/install

cmake \
    -D BUILD_SHARED_LIBS:BOOL=OFF \
    -D CMAKE_BUILD_TYPE:STRING=${BUILD_TYPE} \
    -D CMAKE_CXX_COMPILER:FILEPATH="c++" \
    -D CMAKE_VERBOSE_MAKEFILE:BOOL=OFF \
    -D CMAKE_SKIP_RULE_DEPENDENCY=ON \
    -D CMAKE_INSTALL_PREFIX:PATH=${INSTALL_DIR} \
    -D CMAKE_CXX_FLAGS:STRING="-g -fpermissive -fPIC" \
    -D CMAKE_EXE_LINKER_FLAGS:STRING="-lgfortran" \
    \
    -D Trilinos_ENABLE_INSTALL_CMAKE_CONFIG_FILES:BOOL=ON \
    -D Trilinos_ENABLE_DEBUG=OFF \
    -D Trilinos_ENABLE_Fortran:BOOL=OFF \
    -D Trilinos_ENABLE_ALL_PACKAGES:BOOL=OFF \
    -D Trilinos_ENABLE_ALL_OPTIONAL_PACKAGES:BOOL=OFF \
    -D Trilinos_VERBOSE_CONFIGURE:BOOL=OFF \
    -D Trilinos_ENABLE_STRONG_CXX_COMPILE_WARNINGS=OFF \
    -D Trilinos_ENABLE_STRONG_C_COMPILE_WARNINGS=OFF \
    -D Trilinos_ENABLE_SHADOW_WARNINGS=OFF \
    \
    -D TPL_ENABLE_SuperLUDist:BOOL=ON \
    -D   TPL_SuperLUDist_LIBRARIES="${SUPERLUDIST}/lib/libsuperlu_dist.a" \
    -D   TPL_SuperLUDist_INCLUDE_DIRS="${SUPERLUDIST}/include" \
    \
    -D Trilinos_ENABLE_ShyLU_NodeTacho:BOOL=ON \
    -D   Tacho_ENABLE_INT_INT=ON \
    -D   Tacho_ENABLE_TESTS=OFF \
    -D   Tacho_ENABLE_EXAMPLES=OFF \
    -D   ShyLU_NodeTacho_ENABLE_EXAMPLES=OFF \
    -D   ShyLU_NodeTacho_ENABLE_TESTS=OFF \
    \
    -D Kokkos_ENABLE_OPENMP:BOOL=${USE_OPENMP} \
    -D Kokkos_ENABLE_PTHREAD:BOOL=${USE_PTHREADS} \
    -D Kokkos_ENABLE_TESTS:BOOL=OFF \
    \
    -D TPL_ENABLE_LAPACK:BOOL=ON \
    -D   TPL_LAPACK_LIBRARIES:FILEPATH="${LAPACK_LIB}" \
    -D TPL_ENABLE_BLAS:BOOL=ON \
    -D   TPL_BLAS_LIBRARIES:FILEPATH="${BLAS_LIB}" \
    \
    -D TPL_ENABLE_MATLAB:BOOL=ON \
    -D   MATLAB_ROOT:FILEPATH="${MATLAB_INC}" \
    -D   MATLAB_ARCH="glnxa64" \
    \
    -D Kokkos_ENABLE_DEBUG_BOUNDS_CHECK:BOOL=ON \
    \
    $TRILINOS_DIR
