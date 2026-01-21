rm -rf C*

export PARMETIS_ROOT=/home/acerjan/Software/karypis_lab/install

cmake .. \
    -DCMAKE_C_FLAGS="-std=c99 -g -DPRNTlevel=0 -DDEBUGlevel=0" \
    -DCMAKE_C_COMPILER=mpicc \
    -DCMAKE_CXX_FLAGS="-std=c99 -g -DPRNTlevel=0 -DDEBUGlevel=0" \
    -DCMAKE_CXX_COMPILER=mpiCC \
    -DCMAKE_CXX_FLAGS="-std=c++11" \
    -DTPL_PARMETIS_INCLUDE_DIRS="${PARMETIS_ROOT}/include" \
    -DTPL_PARMETIS_LIBRARIES="${PARMETIS_ROOT}/lib/libparmetis.a;${PARMETIS_ROOT}/lib/libmetis.a;${PARMETIS_ROOT}/lib/libGKlib.a;" \
    -DCMAKE_INSTALL_PREFIX=../install
