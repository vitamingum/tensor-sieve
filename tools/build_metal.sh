#!/bin/sh
# Local build only. Do not configure PrimeNet or install anything system-wide.
set -eu
cd "$(dirname "$0")/.."
rev=1f58cbc624bc8659f01ee556398bf164f32a500d
if [ ! -d build/gpuowl ]; then
    mkdir -p build/gpuowl
    git -C build/gpuowl init -q
    git -C build/gpuowl fetch --depth=1 https://github.com/gwoltman/gpuowl.git "$rev"
    git -C build/gpuowl checkout --detach FETCH_HEAD
fi
if [ "$(git -C build/gpuowl rev-parse HEAD)" != "$rev" ] || ! git -C build/gpuowl diff --quiet HEAD; then
    echo "Expected unmodified PRPLL $rev in build/gpuowl" >&2
    exit 1
fi
if [ -x /Library/Developer/CommandLineTools/usr/bin/clang++ ]; then
    export DEVELOPER_DIR=/Library/Developer/CommandLineTools
    export SDKROOT="$DEVELOPER_DIR/SDKs/MacOSX.sdk"
    export PATH="$DEVELOPER_DIR/usr/bin:$PATH"
fi
make -C build/gpuowl -j4 METAL=1 CXX="$(command -v clang++)"
