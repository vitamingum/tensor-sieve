# How long does it take to build a modular multiplication tensor?

Apple M4 · 16 December 2026 · C++17 and GMP

The on-demand version stores a binary integer $N$ and answers whether $ab\bmod N=c$ for three indices in $0,\ldots,N-1$. It materializes the whole modulus. It does not enumerate the entries or check primality.

| Decimal digits of $N$ | Exact modulus | Binary payload | First setup | Median setup | Median sample lookup |
|---:|---|---:|---:|---:|---:|
| 10,000,000 | $213\cdot 2^{33219272}-1$ | 4.15 MB | 0.367 ms | 0.159 ms | 0.600 ms |
| 100,000,000 | $111\cdot 2^{332192802}-1$ | 41.52 MB | 3.54 ms | 1.64 ms | 6.46 ms |
| 1,000,000,000 | $441\cdot 2^{3321928085}-1$ | 415.24 MB | 36.24 ms | 17.08 ms | 64.35 ms |

The [benchmark](tensor_size.cpp) rotated the three sizes over nine runs per size. It constructed $N=j2^h-1$ directly from $j,h$ in memory. Timings exclude startup, parsing a decimal string, output, and validation. Payload means the bytes needed for the modulus alone, using decimal MB. Workspace and allocation overhead increase peak memory. If $N$ is already in memory the rule can simply reference it.

Each lookup used $a=2^h$, $b=j$, $c=1$. It wraps exactly once because $ab=N+1$. One factor is small. Two dense billion-digit factors would be a very different workload. The benchmark also checked all 672,399 entries for moduli 2 through 40. The measured bit length $B$ in each large case satisfies $D-1<(B-1)\log_{10}2<B\log_{10}2<D$, so the modulus has exactly $D$ decimal digits.

A literal binary cube contains $N^3$ cells. Even storing only the ones involves $N^2$ positions, one for each input pair. At 10 million decimal digits that is at least $10^{19,999,998}$ positions. A sum of rank-one tensors would also need at least $N$ terms because fixing $a=1$ gives the full $N$-by-$N$ identity matrix. A small evaluation rule is possible because it uses arithmetic directly.

**The open problem is verifying a global property cheaply.** For prime $N$, every slice with nonzero $a$ must be a permutation. For composite $N$, a nonzero factor creates a collision. The identical lookup code handles either case.

Run from the project root using the Mac build helper.

```sh
sh tools/weights_compile.sh tensor_size.cpp tensor_size
build/tensor_size
```

[All 27 measurements](results/tensor_size.csv)
