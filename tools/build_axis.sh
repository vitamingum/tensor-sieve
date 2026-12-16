#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
if [ -x /Library/Developer/CommandLineTools/usr/bin/clang++ ]; then
    export DEVELOPER_DIR=/Library/Developer/CommandLineTools
    export SDKROOT="$DEVELOPER_DIR/SDKs/MacOSX.sdk"
    export PATH="$DEVELOPER_DIR/usr/bin:$PATH"
fi
set --
if [ -d /opt/homebrew/opt/gmp ]; then
    set -- -isystem /opt/homebrew/opt/gmp/include -L/opt/homebrew/opt/gmp/lib
fi
mkdir -p build
"${CXX:-c++}" -O3 -std=c++17 -Wall -Wextra "$@" axis_collision.cpp -lgmpxx -lgmp -o build/axis_collision
