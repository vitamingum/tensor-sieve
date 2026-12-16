#!/bin/sh
# macOS CPU experiment only. No Metal, assignments or network.
set -eu
cd "$(dirname "$0")/.."
if [ -x /Library/Developer/CommandLineTools/usr/bin/clang++ ]; then
    export DEVELOPER_DIR=/Library/Developer/CommandLineTools
    export SDKROOT="$DEVELOPER_DIR/SDKs/MacOSX.sdk"
    export PATH="$DEVELOPER_DIR/usr/bin:$PATH"
fi
mkdir -p build
clang++ -std=c++17 -O3 -Wall -Wextra -isystem /opt/homebrew/opt/gmp/include \
    -L/opt/homebrew/opt/gmp/lib transform.cpp -lgmpxx -lgmp -framework Accelerate -o build/transform
