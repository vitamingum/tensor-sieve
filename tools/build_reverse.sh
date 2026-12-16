#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
if [ -x /Library/Developer/CommandLineTools/usr/bin/clang++ ]; then
    export DEVELOPER_DIR=/Library/Developer/CommandLineTools
    export SDKROOT="$DEVELOPER_DIR/SDKs/MacOSX.sdk"
    export PATH="$DEVELOPER_DIR/usr/bin:$PATH"
fi
mkdir -p build
"${CXX:-c++}" -O3 -std=c++17 -Wall -Wextra reverse_prefix.cpp -o build/reverse_prefix
"${CXX:-c++}" -O3 -std=c++17 -Wall -Wextra reverse_window.cpp -o build/reverse_window
"${CXX:-c++}" -O3 -std=c++17 -Wall -Wextra reverse_mersenne.cpp -o build/reverse_mersenne
