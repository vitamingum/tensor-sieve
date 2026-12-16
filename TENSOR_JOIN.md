# A factor for the ten-worker candidate and a faster batch sieve

15 December 2026 · [Search kernel](tensor_join.cpp) · [Integer audit](audit_tensor_join.py) · [Tests](test_tensor_join.py)

## The 41,149,829-digit example is composite

For the exact base used in [the split-order study](SPLIT_ORDERS.md) and [the elliptic ladder](ELLIPTIC_TENSOR.md), set

$$
 x=6\,469\,693\,230,\qquad D=2^{22},\qquad q=247\,274\,277\,961\,729.
$$

Then $x^D\bmod q=247\,274\,277\,961\,728=q-1$. Thus $q$ is a proper divisor of $N=x^D+1$. A check takes just 22 squarings of small residues. This is a complete compositeness proof independent of the sieve, the elliptic construction and any unproved assumptions. It does not need $q$ itself to be prime, although trial division through its square root confirmed that too.

~~~python
q = 247274277961729
r = 6469693230
for _ in range(22):
    r = r*r % q
assert r == q-1
~~~

[All 23 residues](results/tensor_factor_trace.csv) are included. The factor satisfies $q=1+29\,477\,391\cdot 2^{23}$. The earlier search through $2^{44}$ ended before this factor. The new $2^{48}$ batch found it. A [separate segmented search](tensor_targets.cpp) on the individual base confirmed it. The result concerns this generalized Fermat number only. It does not decide any Mersenne number.

## The scaling gain

For $K=n^4$ bases choose four lists of length $n$. The candidate at $(i,j,k,l)$ is
$$
 N_{ijkl}=(a_i b_j c_k d_l)^D+1.
$$
Index zero on the four axes uses $(266,255,299,319)$, whose product is the retired base. The remaining entries use 124 successive distinct primes starting at 137 in blocks of 31, doubling the first block. Each nonzero index has a unique prime marker larger than 29, so all $32^4=1\,048\,576$ cells give distinct even bases. They range from 41,149,829 to 47,304,394 decimal digits after exponentiation and adding 1. No giant decimal expansions were constructed.

Every prime divisor $q$ of a candidate is odd, and the order of its base modulo $q$ is exactly $2D$, since $D$ is a power of two. Thus we need only primes $q=1+2Du$. All axis entries are smaller than any such $q$. For fixed $q$ the tensor of $N_{ijkl}-1$ is the outer product of the four vectors of $D$th powers. In particular it has rank one over $\mathbb F_q$. The tensor of $N_{ijkl}$ includes an additional all-ones term.

A cell is zero modulo $q$ exactly when
$$
 a_i^D b_j^D=-c_k^{-D}d_l^{-D}\pmod q .
$$

Compute only $4n$ powers and use one batch inversion for the two right-hand axes. Build two lists of $n^2$ pair products and hash the left keys. Keep every repeated key and compare full residues after any hash collision. Every match gives a divisor. The mathematical gain is the separation into two lists. Hashing is an implementation choice. This is a form of meet-in-the-middle search, and I have not established novelty or compared it with optimized external distributed-search software. [PrimeGrid has an established generalized Fermat program](https://www.primegrid.com/forum_thread.php?id=5674&menu=top).

For fixed exponent and machine-width primes, with $P$ primes and $H$ matching pairs including duplicates across primes, expected work under ordinary hash distribution is
$$
 O\big(P\sqrt K+H+K\big)
$$
plus prime enumeration, compared with $O(PK)$ for scanning all cell pairs. More precisely the setup inside each prime also costs $O(n\log D+\log q)$ modular operations. Output initialization and the least-factor array cost $O(K)$ once. The working key table has $O(\sqrt K)$ entries. The implementation buffers the $H$ hits. The deterministic sorting alternative needs $O(P\sqrt K\log K+H+K)$ work plus setup. Thus the scaling advantage applies to a structured batch. For a single candidate the factor screen is ordinary trial division in a progression.

## Matched measurements

All three native variants calculate the same four sets of powers, inverses and two lists before searching for matches. The dense scan only compares prepared keys, with no per-candidate exponentiation. The sorted variant sorts one side and uses binary search on the other. The runs below were serial on the Apple M4.

| Full batch through $2^{44}$ | Search only | Including setup and output |
|---|---:|---:|
| [Dense scan](results/tensor_join_scan.csv) | 37.320 s | 37.418 s |
| [Sorted lookup](results/tensor_join_sorted.csv) | 4.901 s | 4.995 s |
| [Hash lookup](results/tensor_join_screen.csv) | 1.298 s | 1.392 s |

These are individual full runs. The exported files were compared byte for byte. Hash lookup ran **26.9× as fast as dense scan** and **3.59× as fast as sorted lookup**, including setup and writing results. The independent Python audit is excluded from all three timings. A [prior hash run](results/tensor_join_run.csv) took 1.339 seconds including setup and export. These timings do not estimate total prime-discovery speed.

[Six rotating trials](results/tensor_join_bench.csv) on the same 512 primes, sampled at regular indices of the progression, give the following median search times. Lists are truncated at the stated side length. The sample contains the first prime in the progression, which produces many collisions. It is a matched workload, not an estimate of the average rejection rate.

| Grid side | Candidates | Dense ms | Hash ms | Dense / hash |
|---:|---:|---:|---:|---:|
| 4 | 256 | 0.553 | 0.524 | 1.05× |
| 8 | 4,096 | 1.401 | 0.908 | 1.54× |
| 16 | 65,536 | 9.955 | 1.789 | 5.57× |
| 32 | 1,048,576 | 129.112 | 4.555 | 28.34× |

For every size the sorted lists of all matching index and prime pairs were compared across methods. For eight primes per size, independently powering each base gave the same pairs. Python reproduced the 512-prime hit counts with a different pairing of axes and built-in modular powers.

## What was actually eliminated

| Bound | Eligible primes | Factor hits | Distinct composites | Unclassified |
|---|---:|---:|---:|---:|
| $2^{44}$ | 142,214 | 466,527 | 377,074 | 671,502 |
| [$2^{48}$](results/tensor_join_48.csv) | 2,080,145 | 557,508 | 433,049 | 615,527 |

The deeper pass started from scratch and took 18.98 seconds including setup and export. It eliminated 55,975 additional bases. All **433,049** distinct factor certificates were individually checked with Python integer arithmetic. [Earlier factors](results/tensor_join_hits.csv) and [additional factors](results/tensor_join_extra.csv) are disjoint. Index $((32i+j)32+k)32+l$ maps to the four axes in [the audit](audit_tensor_join.py). Their complement in $0$ through $1\,048\,575$ is the unresolved set. Absence of a small factor gives no primality certificate.

I also tested [49 individual inputs through $2^{50}$](results/tensor_targets.csv), then [five selected survivors through $2^{54}$](results/tensor_deep.csv). The segmented calculation visited [117,994,378 eligible primes](results/tensor_deep_time.csv) in the latter pass. The earlier $x=49\cdot2^{27}$ candidate with 41,179,702 digits and $x=181\cdot2^{25}$ with 41,034,674 digits have no factor in this range. Among the replacements for 29 in the ten-prime product, 31 and 37 gave composites. The next, 41, gives $x=9\,146\,807\,670$ with 41,780,593 digits and no factor found through $2^{54}$. The replacement 47 has factor 9,891,898,151,927,809. The individual runs overlap the grid and earlier cohorts and are not added to the grid totals. Zero in the individual factor column means unclassified.

## Can the tensor also skip a primality ladder?

### A true jump with a known divisor

Work over the field of $q=247\,274\,277\,961\,729$ above. For sign $s$, $d=a^3+sa$ and $S=(da,d^2)$ on $Y^2=X^3+s d^2 X$, consider the original elliptic tests at $a=82$ on both signs and $a=67$ on the plus sign. The matrices for multiplication by scalars can now be evaluated at a reduced index. The [jump calculation](quotient_elliptic.py) finds
$$
 q=15\,568\,473^2+2\,212\,900^2.
$$
The [sum-of-squares point count](https://arxiv.org/pdf/0912.2116#page=2) and the quadratic twist sign give a candidate period. The implementation checks the period directly and removes every unnecessary prime factor, then checks the exact order again. This last step makes the calculation independent of the formula used to suggest the period.

For the plus seed 82, $S$ has order $123\,637\,154\,549\,338$ over this field. For $h=2^{20}$ the 68,348,354-bit scalar $K=x^{2h-1}$ reduces to 95,329,598,539,594. The scalar $m=x^{2h}$ reduces to 16,495,820,525,340. In particular $[m]S$ is finite with normalized abscissa 213,640,749,063,562. It fails the necessary identity $[m]S=O$ from the [pairing construction](PAIRING.md). [The reduced calculation](results/tensor_jump.csv) matched [a full walk](results/factor_ladder.csv) on all three seeds at both checkpoints. That replay used every bit of $K$ and then multiplied by $x$, all modulo $q$. It was never a walk modulo $N$.

This jump requires the divisor. It gives an exact diagnostic of the failed curve condition. The divisor already settled compositeness and the jump saves no additional discovery work.

### A barrier to reusing the same rank-one encoding

Consider a shared right-to-left powering table for base 23. At level $t$ let $C=23^{2^t}$ and store the least nonnegative integer residue of $C$ at each candidate $N_{ijkl}$. At $t=24$ no entry has wrapped and the table has rank one. At $t=25$, the first change occurs exactly for
$$
 a_i b_j c_k d_l < 23^8 = 78\,310\,985\,281 .
$$
There are 538,873 such entries. These facts require no large exponentiation.

Flatten two axes against two and sort each side by its product. Subtract the residue matrix from the constant matrix $C$. A row of the difference is positive for an initial interval and zero elsewhere, since its entries are multiples $N\lfloor C/N\rfloor$. Distinct positive interval lengths give linearly independent rows over the rationals, by selecting their rightmost positive columns. Restoring the constant matrix can reduce rank by at most one. [The three pairings](results/tensor_join_rank.csv) at side 32 have 387, 454 and 471 distinct positive lengths. Thus the ordinary tensor rank over the rationals of this particular canonical residue array is **at least 470 after just one change of level**. The proof applies to a particular representation. A nonlinear encoding, a different exponent schedule or a factor-specific quotient is outside its scope.

## Reproduction

On the Mac use the existing Command Line Tools build. Redirections here use the build directory so that original timings are preserved. The audit with a path regenerates the additional certificates and rank tables.

~~~
sh tools/build_cpu.sh
build/tensor_join bench > build/bench.csv
build/tensor_join screen > build/fast.csv
build/tensor_join scan > build/dense.csv
build/tensor_join sorted > build/sorted.csv
cmp build/fast.csv build/dense.csv
cmp build/fast.csv build/sorted.csv
build/tensor_join screen 48 > build/deep.csv
python3 audit_tensor_join.py build/deep.csv
build/tensor_targets 50 < data/tensor_targets.csv
build/tensor_targets 54 < data/tensor_deep.csv
build/factor_ladder
python3 quotient_elliptic.py
python3 -m unittest -q test_tensor_join
~~~

