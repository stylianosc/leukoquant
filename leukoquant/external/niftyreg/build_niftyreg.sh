#!/bin/bash
# Builds source/ (CPU only) into an installation folder: bin/ (reg_aladin, reg_f3d, reg_resample, ...), lib/ and include/.
# gif/build_gif.sh calls this script, so it is needed alone only for the NiftyReg programs.
#
# Usage: build_niftyreg.sh <install_prefix>
# Needs CMake 3.18 and a C++17 compiler (GCC 9 or later); CC and CXX choose another compiler than gcc and g++. JOBS: number of
# files compiled at the same time.
set -euo pipefail
PREFIX=$(mkdir -p "${1:?Usage: build_niftyreg.sh <install_prefix>}" && cd "$1" && pwd)
SOURCE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/source
BUILD=$(mktemp -d); trap 'rm -rf "$BUILD"' EXIT

# -ffp-contract=off: no fused multiply-add. It rounds once instead of twice, so with it the results would depend on the
# compiler and the processor.
# The programs must not contain the folders of this computer. Error messages name the source file: -ffile-prefix-map takes its
# folder away. GCC also puts the folder into the names of functions that it compiles for several processors: install/strip leaves
# out the table of names.
FLAGS="-ffp-contract=off -ffile-prefix-map=$SOURCE=niftyreg"
cmake -S "$SOURCE" -B "$BUILD" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_C_COMPILER="${CC:-gcc}" -DCMAKE_CXX_COMPILER="${CXX:-g++}" \
    -DCMAKE_C_FLAGS="$FLAGS" -DCMAKE_CXX_FLAGS="$FLAGS" -DCMAKE_INSTALL_PREFIX="$PREFIX"
make -C "$BUILD" -j "${JOBS:-4}" install/strip
# The installation rules of NiftyReg leave out some headers that programs built on it need
cp "$SOURCE"/reg-lib/*.h "$PREFIX/include/"
echo "NiftyReg is in $PREFIX"
