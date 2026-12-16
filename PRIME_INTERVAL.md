# Can we binary search record-sized prime candidates?

16 December 2026 · Apple M4 · [Projection data](results/interval_projection.csv) · [Calculation](interval_projection.py)

**Yes for this family. Almost all the work comes before the first answer.** For a real block of 64 numbers with about 41.24 million decimal digits each, the shared calculation takes 137,000,186 successive squares before probing the interval. On the empty path, five probes add just 187 squares. The shared modulus has 8,768,018,123 bits, about 1.096 GB per packed residue before any workspace. Searching by halves saves very little once we pay for that calculation.

## What we measured at full width

Two surviving centers have heights 137,000,691 and 137,001,051. Their neighbors are $9\cdot 2^h\pm1$, with 41,241,319 and 41,241,427 digits respectively. [The earlier screen](results/paired_screen.csv) found no factors up to a billion for these four integers. **All four remain unclassified.**

| Calculation | Median per round | Projection at constant throughput |
|---|---:|---:|
| First lower neighbor, multicore weighted transform | 30.875 ms | 49.0 days |
| First pair, multicore weighted transform | 62.920 ms | 99.8 days |
| Second pair, multicore weighted transform | 64.759 ms | 102.7 days |
| First pair, single-threaded GMP | 684.18 ms | 2.97 years |
| Second pair, single-threaded GMP | 685.03 ms | 2.97 years |
| Two pairs run serially, single-threaded GMP | 1.3692 s | about 5.94 years |
| Four candidates packed, single-threaded GMP | 1.3980 s | 6.07 years |

The full-width experiments timed **short sequences**, with no long-running proof started or new checkpoint retained. Projections multiply per-round times by the complete round count, excluding setup of the arithmetic library, GCDs, output, checkpoints, retries and verification. A year is 365.25 days. Timers include squaring and reduction. The paired direct test needs $h-2$ rounds. The four-candidate projection assumes the empty path for two retained centers. A positive first probe adds one round to the binary search. The separate comparison assumes both pairs are checked through completion. Stopping at an early hit can favor separate tests.

* [Four candidates in one product](results/interval_record.csv). Eight timed rounds in alternating order after one warmup. Every combined result projected correctly onto both pair moduli. The warmup also matched ordinary GMP division. Serial timing uses the median of each round's sum. The combined step was 2.1% slower on this sample. The two implementations use specialized reduction.
* [One lower neighbor](results/interval_transform.csv). Eight blocks of 64 steps. The first eight steps and one additional step after every block were compared with GMP.
* [Two candidates per transform](results/interval_pair.csv). Six blocks of 32 steps at each height. The first four steps and one additional step after every block were compared with GMP. The multicore code ran 10.87× and 10.58× faster per round than the corresponding one-thread GMP pair code. Both the arithmetic and thread count changed. This comparison establishes no speedup over an equally optimized conventional test or a GPU. The single-neighbor measurement used the lower sign only.

A 24-hour test at this height requires about **0.631 ms per step**, or about 49× the observed single-neighbor throughput. Shorter chains would lower that throughput requirement.

## Scaling beyond four candidates

The first 32 consecutive centers in the earlier screen have $k=22{,}833{,}364$ through $22{,}833{,}395$. The projection script rechecked all 57 reported divisors by modular arithmetic. Seven candidates at distinct centers remain. These are a different sample from the four timed candidates above.

| Batch | Bits in product | Empty-path probes | Linear / $B\log_2 B$ from four-candidate GMP | Linear / $B\log_2 B$ from fast pair |
|---|---:|---:|---:|---:|
| Original 64 | 8,768,018,123 | 5 | 97.1 / 110.5 years | 8.74 / 10.30 years |
| Seven survivors | 959,001,950 | 3 | 10.62 / 10.92 years | 349 / 372 days |

**Both columns are scenarios.** Starting with measured time $t_0$ at width $B_0$, the models use $t_0B/B_0$ and $t_0B\log_2 B/(B_0\log_2 B_0)$. They are neither bounds nor confidence intervals. The fast pair has a particularly simple modulus. Transferring its efficiency to a product of many centers would require a new implementation. Memory limits and reduction costs could dominate. The empty path uses $h_b$ steps, and even the longest path for the raw window uses only five more. The setup alone accounts for over 99.9998% of the trace steps.

For comparison, simply running 32 fast pair tests serially at the first pair's rate would take about 8.74 years at these heights, before screening. Sifting out known composites offers a demonstrable reduction in the number of tests. Binary search would benefit from computing the prefix signal with far fewer steps or much smaller residues.

## Why the search works

Use the [paired generator](PAIRED_GENERATOR.md) with $h_k=6k+3$, $t_k=9\cdot 2^{h_k}$, $N_{k,\pm}=t_k\pm1$. For $1\le a\le b<2a$, form $B$ as the product of the neighbors in this interval. Either sign and any centers may be omitted. The formula below concerns the retained candidates only. Set

$$
s_0=-8483805110/10604499373\pmod B,\quad
s_{r+1}=s_r^2-2\pmod B,\quad D_r=\gcd(B,s_r-2).
$$

Then

$$
P(m)=\frac{D_{h_m}}{D_{h_a-1}}=
\prod_{\substack{a\le k\le m,\ s=\pm1\\ N_{k,s}\text{ retained and prime}}}N_{k,s}.
$$

The yes/no question $P(m)>1$ stays true once a prime has appeared. Primality at the midpoint alone gives no such direction. The initial divisor $D_{h_a-1}$ removes factors already present and can exceed one.

**Proof.** The identity $s_r-2=(s_{r-1}-2)s_{r-2}^2$ holds modulo $B$ for $r\ge2$. Thus $D_{r-1}$ divides $D_r$. A new increase at $r\ge h_a$ requires a prime $q\mid B$ dividing $s_{r-2}$.

Write $v=((5+12i)/13)^9$, with $i^2=-1$. The denominator is invertible because all centers are $\pm6$ modulo 13. We have $s_j=v^{2^j}+v^{-2^j}$. Vanishing at $r-2$ gives $v^{2^{r-1}}=-1$ modulo $q$, forcing order $2^r$. Every $q$ is odd and $i^q=\pm i$, so $v^q$ equals $v$ or its inverse. Hence $q\equiv\pm1\pmod {2^r}$.

Put $H=2^{h_a}$. Every retained candidate is $\pm1$ modulo $H$ and at most $9\cdot2^{12a-3}+1=(9/512)H^2+1<(H-1)^2$. If $q$ divides one, its cofactor is also $\pm1$ modulo $H$. A nontrivial cofactor and $q$ would both be at least $H-1$, a contradiction. So $q$ is an entire prime neighbor. The same argument and distinctness of the candidates ensure $q$ occurs only once in $B$.

The paired generator proves every prime neighbor at $k$ has $s_{h_k-2}=0$ modulo that prime. Uniqueness of the order forces $r=h_k$. The next two values are $-2$ and $2$, and $2$ is fixed, so no earlier step could have given $2$ modulo this odd prime. Every retained prime enters exactly once at its own height. This proves the formula even when the composites share factors.

[The prototype](prime_interval.py) uses the compressed trace of the power tensor. It caches the last negative probe and includes an empty sentinel. One final prefix product also suffices if all prime outputs are wanted. For $k=8$ through 15 the answers through 12, 10 and 9 are yes, yes, no. Both neighbors at 12 are composite. The first successful center is 10, with two primes. In [eight small end-to-end comparisons](results/interval_summary.csv) the binary method was slower every time. At 32 through 63 it used 381 large squarings versus 5,000 smaller ones and took 10.727 ms versus 0.670 ms.

## Arithmetic for the full-width timings

For the [four-candidate calculation](interval_record.cpp) put $n=2h_a$ and $m=2h_b$. The modulus is $(81\cdot2^n-1)(81\cdot2^m-1)$. Replace each multiple of $6561\cdot2^{n+m}$ by the same multiple of $81(2^n+2^m)-1$ and repeat until a final conditional subtraction suffices.

For the [fast pair](interval_pair.cpp) use $n=2h$ and $D=2^{24}$ slots with place values $2^{\lceil in/D\rceil}3^{\lceil4i/D\rceil}$. The last value at $i=D$ is $81\cdot2^n$, congruent to one modulo the pair. The four factors of three are at the start of equal quarters. Squaring the certified twist for $9\cdot2^h$ gives the twist needed here. Each raw convolution weight is a product of one factor from $\{1,2\}$ and one from $\{1,3\}$ by the ceiling inequalities. With $w=\lceil n/D\rceil$, each centered digit has absolute value at most $2^{w-1}$ times a multiplier $1+2e_i$, where $e_i$ marks four slots. For each fixed output, summing $(1+2e_i)(1+2e_j)$ over $i+j$ equal to that index modulo $D$ gives at most $D+32$. Thus $6(D+32)2^{2w-2}$ bounds each raw coefficient in absolute value. Both field primes exceed twice that bound, allowing exact signed recovery. The original lower-neighbor mode uses two factors of three.

## Reproduce

The Python tests and projection use the standard library and the saved measurements. The native commands target macOS with GMP and the command line tools. Run the timing commands separately on an idle machine. They overwrite the corresponding timing files.

```sh
python3 -m unittest -q test_prime_interval
python3 prime_interval.py 8 15
python3 -c "from weight_fields import verify; print([len(verify(s)) for s in ('interval','interval_pair','interval_small')])"
python3 interval_projection.py

sh tools/weights_compile.sh interval_bench.cpp interval_bench
sh tools/weights_compile.sh interval_record.cpp interval_record
sh tools/weights_compile.sh interval_transform.cpp interval_transform
sh tools/weights_compile.sh interval_pair.cpp interval_pair
python3 interval_study.py
build/interval_record record > results/interval_record.csv
build/interval_transform > results/interval_transform.csv
build/interval_pair record > results/interval_pair.csv
python3 interval_projection.py
```
