#!/bin/bash
# Builds the programs of NiftySeg (seg_maths, seg_EM, seg_LabFusion, seg_LoAd, seg_stats, ...) from source_latest/, and runs the test of
# the distance maps. The two programs of BaMoS are not part of NiftySeg: ../bamos/build_bamos.sh.
#
# Usage: build_niftyseg.sh <install_prefix>
#   <install_prefix>/bin/seg_*        bin/ has copies of them
#   <install_prefix>/niftyreg         the NiftyReg of this repository, whose image headers and zlib wrapper NiftySeg uses
# Needs CMake 3.18, zlib and GCC 9 or later; CC and CXX choose another compiler than gcc and g++. JOBS: number of files compiled at the
# same time. TESTS=0: do not run the test.
set -euo pipefail
PREFIX=$(mkdir -p "${1:?Usage: build_niftyseg.sh <install_prefix>}" && cd "$1" && pwd)
EXTERNAL=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
SOURCE=$EXTERNAL/niftyseg/source_latest
BUILD=$(mktemp -d); trap 'rm -rf "$BUILD"' EXIT
REG=$PREFIX/niftyreg; EIGEN=$EXTERNAL/niftyreg/source/third-party

"$EXTERNAL/niftyreg/build_niftyreg.sh" "$REG"

# No folders of this computer in the programs, as in build_niftyreg.sh. CMake does not know that the libraries of NiftyReg need zlib, so
# zlib comes last in every link command (CMAKE_CXX_STANDARD_LIBRARIES).
FLAGS="-I$REG/include -ffile-prefix-map=$EXTERNAL/= -ffile-prefix-map=$PREFIX/="
cmake -S "$SOURCE" -B "$BUILD" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_C_COMPILER="${CC:-gcc}" -DCMAKE_CXX_COMPILER="${CXX:-g++}" \
    -DUSE_SYSTEM_EIGEN=ON -DEIGEN_INCLUDE_DIR="$EIGEN" -DCMAKE_CXX_STANDARD=17 -DCMAKE_CXX_STANDARD_REQUIRED=ON \
    -DCMAKE_C_FLAGS="$FLAGS" -DCMAKE_CXX_FLAGS="$FLAGS" -DCMAKE_POLICY_DEFAULT_CMP0065=NEW \
    -DCMAKE_EXE_LINKER_FLAGS="-L$REG/lib" -DCMAKE_CXX_STANDARD_LIBRARIES=-lz -DCMAKE_INSTALL_PREFIX="$PREFIX"
make -C "$BUILD" -j "${JOBS:-4}" install/strip

if [ "${TESTS:-1}" != 0 ]; then     # with the flags of the build, so that the test sees the same arithmetic
    "${CXX:-g++}" -std=c++17 -O3 -DNDEBUG -I"$REG/include" -I"$SOURCE/seg-lib" -I"$SOURCE/nifti" -I"$SOURCE/win32" -I"$EIGEN" \
        -o "$BUILD/test" "$SOURCE/tests/test_seg_fast_marching.cpp" "$SOURCE/seg-lib/_seg_FMM.cpp"
    "$BUILD/test"
fi
echo "The programs of NiftySeg are in $PREFIX/bin"
