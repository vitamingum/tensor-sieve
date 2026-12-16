#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
if [ -x /Library/Developer/CommandLineTools/usr/bin/clang++ ]; then
    export DEVELOPER_DIR=/Library/Developer/CommandLineTools
    export SDKROOT="$DEVELOPER_DIR/SDKs/MacOSX.sdk"
    export PATH="$DEVELOPER_DIR/usr/bin:$PATH"
fi
mkdir -p build
for name in parity_scan parity_folds parity_blocks; do
    "${CXX:-c++}" -std=c++17 -O3 -Wall -Wextra "$name.cpp" -o "build/$name"
done
