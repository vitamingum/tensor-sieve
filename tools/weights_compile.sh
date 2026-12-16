#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
if [ -x /Library/Developer/CommandLineTools/usr/bin/clang++ ]; then
    export DEVELOPER_DIR=/Library/Developer/CommandLineTools
    export SDKROOT="$DEVELOPER_DIR/SDKs/MacOSX.sdk"
    export PATH="$DEVELOPER_DIR/usr/bin:$PATH"
fi
mkdir -p build
"${CXX:-c++}" -O3 -std=c++17 -Wall -Wextra -I. -isystem /opt/homebrew/opt/gmp/include -L/opt/homebrew/opt/gmp/lib "${1:-weight_run.cpp}" -framework Accelerate -lgmpxx -lgmp -o "build/${2:-weight_run}"
