#!/bin/bash
# Builds the two programs of BaMoS, Seg_BiASM and Seg_Analysis, from source/, and runs their tests. seg_maths, the third program that
# BaMoS_WMH_200826_local.sh needs, comes from NiftySeg: ../niftyseg/build_niftyseg.sh.
#
# Usage: build_bamos.sh <install_prefix>
#   <install_prefix>/bin/{Seg_BiASM,Seg_Analysis}     bin/ has copies of them
# Needs CMake 3.18, zlib and GCC 9 or later; CC and CXX choose another compiler than gcc and g++. JOBS: number of files compiled at the
# same time. TESTS=0: do not run the tests. TESTS=all: also those that try every one of the 2^32 float values (an hour).
set -euo pipefail
PREFIX=$(mkdir -p "${1:?Usage: build_bamos.sh <install_prefix>}" && cd "$1" && pwd)
SOURCE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/source
BUILD=$(mktemp -d); trap 'rm -rf "$BUILD"' EXIT

# -ffile-prefix-map and strip: no folders of this computer in the programs
FLAGS="-ffile-prefix-map=$SOURCE=bamos"
cmake -S "$SOURCE" -B "$BUILD" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_C_COMPILER="${CC:-gcc}" -DCMAKE_CXX_COMPILER="${CXX:-g++}" \
    -DCMAKE_C_FLAGS="$FLAGS" -DCMAKE_CXX_FLAGS="$FLAGS" -DINSTALL_PRIORS=OFF -DCMAKE_INSTALL_PREFIX="$PREFIX"
make -C "$BUILD" -j "${JOBS:-4}"
mkdir -p "$PREFIX/bin"
for program in Seg_BiASM Seg_Analysis; do
    install -m 755 -s "$BUILD/seg-apps/$program" "$PREFIX/bin/"
done

if [ "${TESTS:-1}" != 0 ]; then
    cd "$BUILD"     # some tests write temporary files into the current folder
    for test in seg-lib/test_bamos_*; do
        [ -x "$test" ] && [ -f "$test" ] || continue
        case $(basename "$test") in
            test_bamos_expf | test_bamos_logf | test_bamos_no_fma) [ "${TESTS:-1}" = all ] || continue ;;
        esac
        echo "== $(basename "$test")"; OMP_NUM_THREADS=1 "$test"
    done
    echo "== test_znz_cache"; nifti/test_znz_cache "$BUILD"
fi
echo "Seg_BiASM and Seg_Analysis are in $PREFIX/bin"
