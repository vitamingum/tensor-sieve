# Speed of the paired primality test

15 December 2026 · Apple M4 · one CPU thread · C++17, Clang, GMP 6.3.0

**The fastest full scan used separate Lucas–Lehmer–Riesel and Proth tests.** At 41,241,319 digits, sharing a square was faster per round. Once the conventional pair of tests shared a square too, the tensor method and the conventional method were within 0.3% of each other.

## Complete tests on 8,680 pairs

Each method classified both neighbors $L=t-1$ and $U=t+1$, with $t=j2^h$. The candidates are the same previously screened [8,680 pairs](results/paired_scan.csv), or 17,360 individual integers. The table sums time spent running each method over the whole set. The shared sieve and file operations are excluded. All exact verdicts agreed on all 2,401 prime outputs and 14,959 composites. Neither screen had a false positive in this sample.

| Implementation | Time for all pairs | What a positive result means |
|---|---:|---|
| LLR and Proth separately, folded reduction | **2.024 s** | Prime |
| Two tensor traces separately, folded reduction | 2.109 s | Prime |
| LLR and Proth packed together, folded reduction | 2.674 s | Prime |
| Paired tensor, folded reduction | 2.740 s | Prime |
| LLR with ordinary division and Proth with GMP powering | 4.590 s | Prime |
| GMP probable-prime function, parameter 25 | 4.672 s | Screen, library may also certify small inputs |
| Miller–Rabin, one round at base 3 | 4.835 s | Probable prime |
| Two tensor traces separately, ordinary division | 5.264 s | Prime |
| Paired tensor as originally implemented | 7.624 s | Prime |

LLR abbreviates Lucas–Lehmer–Riesel. At this mix of sizes, the optimized paired tensor used **35.4% more time** than separate optimized LLR and Proth tests. Its own speedup from changing modular reduction was 2.78×. Faster reduction helps both exact approaches. The two screens used general-purpose arithmetic and were not given specialized reduction. They are included for context.

Each input was timed once per method with rotating order. The method totals weight larger inputs more heavily because they take longer. See the [per-input times](results/paired_speed_broad.csv) and [median per size](results/paired_speed_summary.csv).

## The fixed family

These are end-to-end medians in milliseconds for both candidates $9\cdot2^{6k+3}\pm1$. Seven batches per input, with repeated calls for faster cases. The proof columns all use folded reduction. The 67-bit pair is prime on both sides. Both sides of the other six pairs were composite. Small differences should not be taken as a ranking beyond this implementation and hardware.

| Bits each | $k$ | Joint tensor | Separate tensor | Separate LLR + Proth | Packed LLR + Proth | MR base 3 | GMP 25 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 67 | 10 | 0.00424 | 0.00707 | 0.00592 | 0.00395 | 0.00449 | 0.0139 |
| 247 | 40 | 0.0232 | 0.0277 | 0.0257 | 0.0208 | 0.0226 | 0.0226 |
| 415 | 68 | 0.0547 | 0.0639 | 0.0602 | 0.0518 | 0.0707 | 0.0617 |
| 1,135 | 188 | 0.510 | 0.410 | 0.397 | 0.496 | 0.670 | 0.613 |
| 2,371 | 394 | 2.757 | 2.255 | 2.221 | 2.735 | 4.946 | 4.409 |
| 4,387 | 730 | 12.595 | 9.031 | 8.899 | 12.527 | 24.081 | 22.414 |
| 8,311 | 1,384 | 65.096 | 44.188 | 44.102 | 63.459 | 128.311 | 122.766 |

[Raw fixed-family timings](results/paired_speed_fixed.csv) include all nine methods. In both complete experiments timing starts from $(h,j)$ after the common eligibility check. It includes building the numbers, generating the starting values, modular arithmetic, and obtaining both answers. The positive screen flags are kept separately from the proven-prime flags.

## Actual 41,241,319-digit operands

I measured the pair $9\cdot2^{137000691}\pm1$. Each measurement advances **both** numbers one round on one CPU thread. These are inner-loop measurements. Neither full primality check is complete. Both records remain unclassified.

| Folded implementation | Median per pair round | Minimum to maximum |
|---|---:|---:|
| Joint tensor | **688.2 ms** | 681.3–696.3 ms |
| Packed LLR + Proth | 690.0 ms | 682.8–694.6 ms |
| Separate LLR + Proth | 743.9 ms | 739.9–748.2 ms |
| Separate tensor traces | 745.2 ms | 739.7–779.5 ms |

The [16 measured rounds](results/paired_speed_rounds.csv) cover steps 25 through 40. Each method ran four times in each position using a balanced order. Preparation, the initial 24 steps, projecting residues back onto the individual candidates and final checks are outside these timings. After each round, both packed residues were projected and checked against the corresponding separate residues. The timing harness discarded the residues after the experiment. The previous saved proof checkpoint remains at step four.

A [separate four-round control](results/paired_speed_width.csv) compared division and folding on the very same inputs and checked the entire output for equality. With plain division the joint tensor step took 3.824 s, versus 0.689 s using folding, a **5.55× arithmetic improvement**. This is the change with the largest effect here. The 16-round comparison then isolates the effect of sharing a square among equally optimized implementations. There is no full-run or GPU speed claim.

## Why these comparisons are possible

All benchmarked inputs have $t\equiv\pm6\pmod{13}$ and $j$ odd with $j\le2^h-3$. The [generator derivation](PAIRED_GENERATOR.md) establishes that 13 is a quadratic nonresidue when either neighbor is prime. These restrictions allow fixed seeds in both conventional tests.

* **Lower neighbor.** LLR uses $V_0=2,V_1=11,V_{i+1}=11V_i-V_{i-1}$. Starting at $V_j$, apply $a\gets a^2-2$ modulo $L$ for $h-2$ steps and test for zero. The discriminant is $117=9\cdot13$. If $L$ is prime, a root $g$ of $X^2-11X+1$ has $g^L=g^{-1}$. Since $(1+g)^2=13g$, we have $g^{(L+1)/2}=13/13^{(L+1)/2}=-1$. Conversely a zero endpoint forces order $2^h$ for $g^j$ modulo any prime divisor, hence the divisor is $\pm1$ modulo $2^h$. The same size argument as in the generator proof excludes a proper divisor.
* **Upper neighbor.** Proth's test checks $13^{(U-1)/2}=-1\pmod U$. If $U$ is prime the chosen seed guarantees this. A pass forces order divisible by $2^h$ modulo every prime factor, which proves primality under the size bound.
* **Packing the conventional tests.** Start with one integer $x$ whose residues modulo $L,U$ are $V_j$ and $13^j$. The update $x\gets x^2-U\pmod{LU}$ subtracts 2 modulo $L$ and zero modulo $U$. Thus it advances both tests with one square. Project after $h-2$ rounds and square once more on the upper side. This extra final square is included in full tests. The [packing code](paired_crt.hpp) makes it possible to isolate the timing benefit of packing from the choice of witness.
* **Folding.** For $N=d2^b+s$, $s=\pm1$, write $x^2=(dq+r)2^b+\ell$, where $0\le r<d$ and $0\le\ell<2^b$. The residue is $r2^b+\ell-sq$ up to a correction by $N$. Here $d$ fits in one machine word, even for the product where $d=j^2$ and $b=2h$. This avoids a full large-integer division.

## Reproduction

From the project root, run

```sh
python3 paired_speed.py --run
python3 -m unittest -q test_paired_speed test_paired_generator
```

The driver uses the project Mac build helper for Clang and GMP. On other platforms compile the [benchmark](paired_speed.cpp) directly with C++17, GMP and a 64-bit unsigned long. Running [the driver](paired_speed.py) without arguments checks the saved logs and rebuilds the [size summary](results/paired_speed_summary.csv) and [full-width summary](results/paired_speed_width_summary.csv). No network, GPU or remote compute is used.
