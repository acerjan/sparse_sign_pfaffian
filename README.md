# Finding the Pfaffian's sign for a sparse skew-symmetric matrix

These scripts allow a user with an arbitrarily structured sparse skew-symmetric matrix $S^\top = -S$ to find the sign of its Pfaffian, $\textrm{sign}[\textrm{Pf}(S)]$. This code does not directly find the Pfaffian itself, but this could be found by coupling the output of this code with existing methods for finding the determinant of sparse matrices, as $\textrm{Pf}(S) = \textrm{sign}[\textrm{Pf}(S)] \sqrt{\textrm{det}(S)}$.

The mathematics and computational strategies used in this code, as well as some examples of its use in systems relevant to materials science and nanophotonics, are discussed in [arXiv:2601.13598](https://arxiv.org/abs/2601.13598), and we would appreciate a citation if you use this code. Our scripts are built upon the Tacho matrix factorization algorithms within the [Trilinos Project](https://trilinos.github.io/), adapted for skew-symmetric matrices following the approach by [Duff](https://www.sciencedirect.com/science/article/pii/S0377042708002203).

At present, this code only works for real sparse skew-symmetric matrices, i.e., where all of the elements are real numbers. For physically relevant calculations, the relevant matrix $M$ is both Hermitian $M^\dagger = M$ and skew-symmetric $M^\top = -M$, meaning that $M$ is purely imaginary. In this case, this code should be used on $S = iM$, noting that for $M$ with size $2n \times 2n$, $\textrm{Pf}(M) = (-i)^n \textrm{Pf}(S)$, see further discussion in section 3B of [arXiv:2601.13598](https://arxiv.org/abs/2601.13598).

This code requires the user to have access to MATLAB and is used by opening a MATLAB terminal with specific external libraries specified. Thus, using these scripts may break your existing MATLAB code with calls to external libraries. For such cases, we recommend the annoying, but straightforward, approach of simply running this step separately and then resuming your calculation in a standard MATLAB terminal.

We understand it would be desirable to have this software accessible from Python. If there is sufficient interest from the community, we would love to do this. To help us assess the community's interest for such an extension (and thus be able to make a strong case for funding to develop this extension), please email Alex Cerjan with 1-2 sentences describing the general problem you are solving using this code and why you would benefit from having a Python interface.

## Installation

Broadly, this code requires compiling Tacho with some algorithms implemented in [SuperLU_DIST](https://github.com/xiaoyeli/superlu_dist). Thus, the installation process begins with the dependencies of SuperLU_DIST, then installing SuperLU_DIST, and finally installing the correct branch of Tacho. Once this is done, the user will be able to launch a special MATLAB terminal that can access Tacho and run the script `get_sign_tacho.m` to find the Pfaffian's sign, see [usage](#usage).

### GKlib, METIS, and ParMETIS

It is convenient to install all three packages from the [Karypis Lab](https://github.com/KarypisLab) to the same directory. Something similar to
```
cd /path_to_where_you_keep_your_software/
mkdir karypis_lab
cd karypis_lab
git clone https://github.com/KarypisLab/GKlib
git clone https://github.com/KarypisLab/METIS
git clone https://github.com/KarypisLab/ParMETIS
mkdir install
```
To configure and install GKlib
```
cd GKlib
make config prefix=${PWD}/../install
make
make install
```
At this point, check that `libGKlib.a` is in `../install/lib/`. Some users have reported that this library is instead installed to `../install/lib64/`, in which case you should copy it to `../install/lib/`.

To configure and install METIS, we first need to select some settings in `metis.h`. From the Karypis lab directory,
```
cd METIS/include
```
open `metis.h` in your favorite editor, and uncomment the two relevant lines so that they read
```
#define IDXTYPEWIDTH 32
```
and
```
#define REALTYPEWIDTH 32
```
Then, change back to the main METIS directory and
```
make config prefix=${PWD}/../install
make
make install
```

To configure and install ParMETIS, from the Karypis lab directory
```
cd ParMETIS
make config prefix=${PWD}/../install
make
make install
```

At this point, you can confirm that `install/lib/` contains `libGKlib.a`, `libmetis.a`, and `libparmetis.a`.

### SuperLU_DIST

To install and configure SuperLU_DIST
```
cd /path_to_where_you_keep_your_software/
git clone https://github.com/xiaoyeli/superlu_dist.git
cd superlu_dist
mkdir install
cd install
```
and then configure from the `install` directory using
```
export PARMETIS_ROOT=/path_to_where_you_keep_your_software/karypis_lab/install

cmake .. \
    -DCMAKE_C_FLAGS="-std=c99 -g -DPRNTlevel=0 -DDEBUGlevel=0" \
    -DCMAKE_C_COMPILER=mpicc \
    -DCMAKE_CXX_FLAGS="-std=c99 -g -DPRNTlevel=0 -DDEBUGlevel=0" \
    -DCMAKE_CXX_COMPILER=mpiCC \
    -DCMAKE_CXX_FLAGS="-std=c++11" \
    -DTPL_PARMETIS_INCLUDE_DIRS="${PARMETIS_ROOT}/include" \
    -DTPL_PARMETIS_LIBRARIES="${PARMETIS_ROOT}/lib/libparmetis.a;${PARMETIS_ROOT}/lib/libmetis.a;${PARMETIS_ROOT}/lib/libGKlib.a;" \
    -DCMAKE_INSTALL_PREFIX=../install
```
These example configuration settings are included in this repository's script `run-conf-superlu.sh`.

### Tacho

To install and configure the relevant portions of Tacho
```
cd /path_to_where_you_keep_your_software/
git clone https://github.com/iyamazaki/Trilinos.git -b tacho-sk
```
then choose and create an installation directory, say
```
mkdir install
```
and from within this directory, configure Tacho using
```
USE_OPENMP=OFF
USE_PTHREADS=OFF
BUILD_TYPE=RELEASE

export TRILINOS_DIR=/path_to_where_you_keep_your_software/Trilinos
export INSTALL_DIR=/path_to_where_you_keep_your_software/install

LAPACK_LIB="/usr/lib/x86_64-linux-gnu/lapack/liblapack.so"
BLAS_LIB="/usr/lib/x86_64-linux-gnu/blas/libblas.so.3"
MATLAB_INC=/usr/local/MATLAB/R2024b

SUPERLUDIST=/path_to_where_you_keep_your_software/superlu_dist/install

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
```
These example configuration settings are included in this repository's script `run-conf-tacho.sh`.

### Final steps

The executable to the altered matlab terminal that can access Tacho can be found in `/path_to_your_trilinos/install/packages/shylu/shylu_node/tacho/matlab/bin/matlab`. We recommend adding a line to your `.bashrc` file such as
```
tacho_matlab() {
    /path_to_your_trilinos/install/packages/shylu/shylu_node/tacho/matlab/bin/matlab -r "addpath('/path_to_your_trilinos/install/packages/shylu/shylu_node/tacho/matlab/bin/');"
}
```

## Usage

From within the `tacho_matlab` terminal, `get_sign_tacho.m` can be called on a real skew-symmetric matrix $S$ as
```
[detPsg,detDsg] = get_sign_tacho(S);
```
such that $\textrm{sign}[\textrm{Pf}(S)]$ is
```
sign_pf_S = detPsg*detDsg;
```
As part of running, this script will return a block of text to the terminal similar to
```
 >> in analyze (blk-size=2, max-match=4) <<
   > using max-weight matching
   > calling SuperLU_DIST MC64(job = 4)
residual = 2.036871e-07 / 1.782851e+03 = 1.142480e-10
 detD = -1
```
The key item to pay attention to is the residual, which is a measure of how accurately the factored form of $S_{\textrm{fac}}$ reproduces $S$. Large values of this residual mean that the calculated Pfaffian's sign should not be trusted. Thus, when sweeping through neighboring $S_t$ along some path parameterized by $t$, we recommend keeping track of the smallest singular value of $S_t$, as $\textrm{sign}[\textrm{Pf}(S_t)]$ can only change sign across locations in $t$ where $\textrm{min}[\textrm{svd}(S_t)] = 0$. For example, this "local gap" can be calculated in MATLAB as
```
local_gap = abs(eigs(S_t,1,'sm'));
```
which, in our experience, can be run without difficulty from within the `tacho_matlab` terminal.

### Figure 2 of arXiv:2601.13598

To regenerate the local topological invariant data shown in figure 2 of [arXiv:2601.13598](https://arxiv.org/abs/2601.13598), run `conf_tacho_tb.m` in `fig2/`. You can compare these results against a dense matrix algorithm for finding the Pfaffian's sign by commenting out the calls to `get_sign_tacho` and uncommenting the calls to `func_sign_pf`.

### Figure 4 of arXiv:2601.13598

To regenerate the energy-resolved fragile topological invariant data shown in figure 4 of [arXiv:2601.13598](https://arxiv.org/abs/2601.13598), run `get_main_localizer_skew_E_sweep.m` in `fig4/` as
```
get_main_localizer_skew_E_sweep(data_fname='ab2_rod_v_sq_02p50_02p50_50_mat.mat');
```
This system is too large to be compared against dense matrix methods. To generate the full frequency range shown in figure 4, change the range in line 24 of `get_main_localizer_skew_E_sweep.m`.


## Contributors

Ichitaro Yamazaki, Chris Siefert, Stephan Wong, Iain Duff, Terry Loring, and Alex Cerjan.