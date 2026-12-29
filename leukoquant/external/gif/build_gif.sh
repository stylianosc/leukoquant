#!/bin/bash
# Builds seg_GIF (CPU only) with the NiftyReg and the NiftySeg of this repository, and runs the tests.
#
# Usage: build_gif.sh <install_prefix>
#   <install_prefix>/bin/seg_GIF                 the program; bin_cpu/seg_GIF is a copy of it
#   <install_prefix>/bin/test_*                  its tests
#   <install_prefix>/niftyreg/bin/reg_*          the NiftyReg programs; niftyreg/cpu/bin has copies of four of them
#   <install_prefix>/niftyseg                    the NiftySeg library
# Needs CMake 3.18, zlib and a C++17 compiler (GCC 9 or later); CC and CXX choose another compiler than gcc and g++. JOBS: number of
# files compiled at the same time. TESTS=0: do not run the tests.
set -euo pipefail
PREFIX=$(mkdir -p "${1:?Usage: build_gif.sh <install_prefix>}" && cd "$1" && pwd)
EXTERNAL=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
BUILD=$(mktemp -d); trap 'rm -rf "$BUILD"' EXIT
REG=$PREFIX/niftyreg; SEG=$PREFIX/niftyseg
# One Eigen for all three, the copy in NiftyReg: GIF needs its layout (Eigen/MatrixFunctions, which a standard release keeps
# under unsupported/), and two versions of a template library must not meet in one program.
OPTIONS=(-DCMAKE_BUILD_TYPE=Release "-DCMAKE_C_COMPILER=${CC:-gcc}" "-DCMAKE_CXX_COMPILER=${CXX:-g++}"
         -DUSE_SYSTEM_EIGEN=ON "-DEIGEN_INCLUDE_DIR=$EXTERNAL/niftyreg/source/third-party")
# No folders of this computer in the programs, as in build_niftyreg.sh. For older projects such as GIF, CMake makes a program
# export the names of all its functions, which strip has to keep; policy CMP0065 turns that off.
NO_PATHS="-ffile-prefix-map=$EXTERNAL/= -ffile-prefix-map=$PREFIX/="

"$EXTERNAL/niftyreg/build_niftyreg.sh" "$REG"

# NiftySeg uses the image headers and the zlib wrapper of NiftyReg, so that both agree on them in one program
cmake -S "$EXTERNAL/niftyseg/source_latest" -B "$BUILD/seg" "${OPTIONS[@]}" -DCMAKE_CXX_STANDARD=17 -DCMAKE_CXX_STANDARD_REQUIRED=ON \
    -DCMAKE_C_FLAGS="-I$REG/include $NO_PATHS" -DCMAKE_CXX_FLAGS="-I$REG/include $NO_PATHS" \
    -DCMAKE_EXE_LINKER_FLAGS="-L$REG/lib -lz" -DCMAKE_SHARED_LINKER_FLAGS="-L$REG/lib -lz" -DCMAKE_INSTALL_PREFIX="$SEG"
make -C "$BUILD/seg" -j "${JOBS:-4}" install

cmake -S "$EXTERNAL/gif/gif_source" -B "$BUILD/gif" "${OPTIONS[@]}" -DNIFTYREG_DIR="$REG" -DNIFTYSEG_DIR="$SEG" \
    -DCMAKE_C_FLAGS="$NO_PATHS" -DCMAKE_CXX_FLAGS="$NO_PATHS" -DCMAKE_POLICY_DEFAULT_CMP0065=NEW \
    -DUSE_OPENMP=ON -DBUILD_GIF_TESTS=ON -DCMAKE_INSTALL_PREFIX="$PREFIX"
make -C "$BUILD/gif" -j "${JOBS:-4}" install/strip

if [ "${TESTS:-1}" != 0 ]; then
    cd "$BUILD"     # some tests write temporary files into the current folder
    for test in "$PREFIX"/bin/test_*; do echo "== $(basename "$test")"; OMP_NUM_THREADS=1 "$test"; done
fi
echo "seg_GIF is $PREFIX/bin/seg_GIF"
