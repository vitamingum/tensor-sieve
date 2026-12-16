#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
if [ -x /Library/Developer/CommandLineTools/usr/bin/clang++ ]; then
    export DEVELOPER_DIR=/Library/Developer/CommandLineTools
    export SDKROOT="$DEVELOPER_DIR/SDKs/MacOSX.sdk"
    export PATH="$DEVELOPER_DIR/usr/bin:$PATH"
fi
if [ -d /opt/homebrew/opt/gmp ]; then
    set -- -isystem /opt/homebrew/opt/gmp/include -L/opt/homebrew/opt/gmp/lib
else
    set --
fi
mkdir -p build
for target in ll lucas_screen blind tower_screen projection verify_ll_file gauss_probe gauss_screen shared_proth proth_redc norm_sieve twin_generator twin_screen tail_sieve orbit_sieve replay_links weight_search; do
    "${CXX:-c++}" -O3 -std=c++17 -Wall -Wextra "$@" "$target.cpp" -lgmpxx -lgmp -o "build/$target"
done
sh tools/weights_compile.sh
sh tools/weights_compile.sh weight_float.cpp weight_float
sh tools/weights_compile.sh fusion.cpp fusion
sh tools/weights_compile.sh deep_fusion.cpp deep_fusion
sh tools/weights_compile.sh fusion_energy.cpp fusion_energy
sh tools/weights_compile.sh endpoint.cpp endpoint
sh tools/weights_compile.sh cut_fourth.cpp cut_fourth
sh tools/weights_compile.sh carry_window.cpp carry_window
sh tools/weights_compile.sh rung_probe.cpp rung_probe
sh tools/weights_compile.sh random_rung.cpp random_rung
sh tools/weights_compile.sh jump_divisor.cpp jump_divisor
sh tools/weights_compile.sh jump_control.cpp jump_control
sh tools/weights_compile.sh jump_symbols.cpp jump_symbols
sh tools/weights_compile.sh tensor_prefix.cpp tensor_prefix
sh tools/weights_compile.sh octic_ladder.cpp octic_ladder
sh tools/weights_compile.sh octic_prefix.cpp octic_prefix
sh tools/weights_compile.sh cyclotomic_tail.cpp cyclotomic_tail
sh tools/weights_compile.sh elliptic_layers.cpp elliptic_layers
sh tools/weights_compile.sh tensor_join.cpp tensor_join
sh tools/weights_compile.sh tensor_targets.cpp tensor_targets
sh tools/weights_compile.sh factor_ladder.cpp factor_ladder
sh tools/weights_compile.sh shadow_record.cpp shadow_record
sh tools/weights_compile.sh fold_product.cpp fold_product
sh tools/weights_compile.sh primality_speed.cpp primality_speed
sh tools/weights_compile.sh paired_screen.cpp paired_screen
sh tools/weights_compile.sh paired_search.cpp paired_search
sh tools/weights_compile.sh paired_speed.cpp paired_speed
sh tools/weights_compile.sh paired_record.cpp paired_record
sh tools/weights_compile.sh interval_bench.cpp interval_bench
sh tools/weights_compile.sh interval_record.cpp interval_record
sh tools/weights_compile.sh interval_transform.cpp interval_transform
sh tools/weights_compile.sh interval_pair.cpp interval_pair
sh tools/build_parity.sh
sh tools/build_reverse.sh
sh tools/build_axis.sh
"${CXX:-c++}" -O3 -std=c++17 -Wall -Wextra -fPIC -shared "$@" order_kernel.cpp -lgmpxx -lgmp -o build/order_kernel.so
"${CXX:-c++}" -O3 -std=c++17 -Wall -Wextra -fPIC -shared "$@" link_kernel.cpp -lgmpxx -lgmp -o build/link_kernel.so
