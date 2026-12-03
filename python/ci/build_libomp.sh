#!/usr/bin/env bash
# Build LLVM's libomp from source for the macOS wheels.
#
# Homebrew's libomp is built for the runner's own macOS version (15 on the
# GitHub runners), and delocate refuses to bundle a library that needs a newer
# macOS than the wheel's MACOSX_DEPLOYMENT_TARGET. Building libomp here with
# the wheel's deployment target lets the wheels install on older macOS.
#
# Usage: build_libomp.sh <install prefix>
# Uses MACOSX_DEPLOYMENT_TARGET from the environment (default 11.0).
set -euo pipefail

PREFIX="$1"
LLVM_VERSION="21.1.5"
TARGET="${MACOSX_DEPLOYMENT_TARGET:-11.0}"
URL="https://github.com/llvm/llvm-project/releases/download/llvmorg-${LLVM_VERSION}"
SHA_OPENMP="4bbfe240f23f873fe5fdd4d65e07b6ec0c0a4721cd0d339018b1f520cee48a08"
SHA_CMAKE="48013d5714a96419bf993a2e5e4c5827377e8cf9c565070731fb2305d50d9511"

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"

fetch() {  # name sha256
  curl -fsSL --retry 5 --retry-delay 10 --retry-all-errors -o "$1.tar.xz" "${URL}/$1-${LLVM_VERSION}.src.tar.xz"
  echo "$2  $1.tar.xz" | shasum -a 256 -c -
  mkdir "$1" && tar -xJf "$1.tar.xz" -C "$1" --strip-components=1
}
fetch openmp "$SHA_OPENMP"
fetch cmake "$SHA_CMAKE"     # LLVM's shared CMake modules, needed by openmp

cmake -S openmp -B build -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX="$PREFIX" \
  -DCMAKE_OSX_DEPLOYMENT_TARGET="$TARGET" \
  -DLLVM_COMMON_CMAKE_UTILS="$WORK/cmake" \
  -DLIBOMP_INSTALL_ALIASES=OFF \
  -DOPENMP_ENABLE_LIBOMPTARGET=OFF \
  -DOPENMP_ENABLE_OMPT_TOOLS=OFF \
  -DLIBOMP_OMPT_SUPPORT=OFF
cmake --build build
cmake --install build

# delocate copies the library into the wheel; give it an @rpath-free id.
install_name_tool -id "$PREFIX/lib/libomp.dylib" "$PREFIX/lib/libomp.dylib"
echo "libomp ${LLVM_VERSION} (macOS >= ${TARGET}) installed in ${PREFIX}"
