# A 58-bit field for the first test of a 41,024,322-digit candidate

15 December 2026 · Apple M4 · [Exact kernel](mixed_ntt.hpp) · [Field proofs](weight_fields.py) · [Optimality checks](weight_optimal.py) · [Cold runs](results/weight_cold.csv)

**The first 128 steps from the real seed took 4.00 s versus 43.58 s for a single-threaded GMP implementation.** This is a ratio of medians over three runs. It includes finding and proving the auxiliary prime, constructing the tables, converting the input, all 128 steps and returning the full result. The run used the 60-bit field. A second, 58-bit field proves that the minimum width derived below is attainable. Both use 64-bit machine words.

The candidate $N=9\cdot2^{136279843}-1$ remains **unclassified**. The measurements cover a tiny fraction of the 136,279,841 steps of this test. The earlier [sieve](PROJECTION_LIMIT.md) reached $2^{35}$ for this candidate. Neither a successful arithmetic comparison nor a nonzero intermediate residue is evidence of primality.

## What changed

For $n=30t+13$ use $x_0=345946302$ and $x_{j+1}=x_j^2-2\bmod N$ for $N=9\cdot2^n-1$. The [generator proof](GENERATOR.md#why-exactly-the-primes-survive) gives primality exactly when $x_{n-2}=0$. Here $t=4542661$. I used the full version to keep the baseline identical across experiments. The [final sign check](PROJECTION_LIMIT.md) can separately save one step.

Previously we could verify a supplied witness quickly while its production remained expensive. This experiment accelerates **production** by lowering the cost of a single step. The number of dependent steps stays the same. The idea from the tensor work was to choose integral coordinates and a reduction in which the multiplication tensor splits into scalar products, with enough information to reconstruct every signed coefficient. The weights and the bound are the important choices. No theorem about RH, abc or the distribution of primes is assumed.

The underlying techniques have substantial prior work. See [Crandall and Fagin on discrete weighted transforms](https://www.researchgate.net/publication/243766641_Discrete_Weighted_Transforms_and_Large-Integer_Arithmetic), [Harvey on fast modular transform arithmetic](https://arxiv.org/abs/1205.2926) and [Sun on Lucas tests for these forms](https://www.mathstat.dal.ca/FQ/Papers1/44-2/quartzhihongsun02_2006.pdf). The specific minimization argument below is a working derivation. I have no priority claim or external review for it.

## The multiplication tensor

Let $D$ be a power of two, $M=9\cdot2^n$ and $N=M-1$. Use place values and radices

$$
 B_i=2^{\lceil in/D\rceil}3^{\lceil 2i/D\rceil},\qquad
 R_i=B_{i+1}/B_i,\qquad B_{i+D}=M B_i .
$$

The two radices at $0$ and $D/2$ absorb a factor of 3 each. All the others are powers of two. Let $x=\sum_{i=0}^{D-1} d_i B_i$ with integer digits $-R_i/2\le d_i<R_i/2$. A product has coefficients

$$
 T_{ijk}=[i+j\equiv k\bmod D]\frac{B_iB_j}{B_{i+j}},\qquad
 c_k=\sum_{i,j} T_{ijk}d_i d_j.
$$

The two ceiling differences lie in $\{0,1\}$, so every nonzero tensor entry lies in $\{1,2,3,6\}$. The denominator uses the **unwrapped** index. Since $M=1\bmod N$, the result is $x^2=\sum c_k B_k\bmod N$. Subtract 2 at digit zero after coefficient recovery, normalize signed digits and return the last carry to position zero.

For fixed $k$, pairing $i$ with $j=k-i\bmod D$ permutes the indices. Cauchy–Schwarz gives $|c_k|\le6\sum_i d_i^2$. For $n=bD+r$, $0\le r<D$, two convenient sufficient bounds are

$$
 C_1=6(D+16)2^{2\lceil n/D\rceil-2},\qquad
 C_2=6(D+3r+64)2^{2b-2}.
$$

The first uses the largest binary width everywhere. The second counts the $r$ wider digits and charges at most $8\cdot4$ extra units per tripled radix. The 60-bit field uses $C_1=216173194430644224$, and the 58-bit field uses $C_2=93898832030466048$.

## A sharp bound and an optimality result

**Scope.** Suppose $D\ge8$ is a power of two, $n=bD+r$ is odd, $b\ge2$ and $0<r<D/4$. Consider place values $A_0=1$, $A_D=M$, $A_{i+D}=MA_i$ with positive even integral radices, integral products $A_{i+j}\mid A_iA_j$ and the same centered digit convention. Use ordinary symmetric lifting of each raw square coefficient from a single odd modulus, before subtracting 2. Take the maximum over all legal digit strings. This excludes redundant carry schemes, multiple fields, sign restrictions from the orbit and other bases outside these assumptions.

**Claim.** The split basis $B$ uniquely minimizes the worst absolute square coefficient. The exact maximum for $B$ is

$$
 \boxed{C_* = 3(D+2r+5)\,2^{2b-1}.}
$$

Putting the whole 9 on the first digit instead gives $9(D+2r+15)2^{2b-1}$. Here $D=8388608$, $b=16$, $r=2062115$, so the hypothesis $4r<D$ holds.

| Layout | Worst absolute coefficient | Minimum bits for an odd modulus above twice that |
|---|---:|---:|
| All 9 at digit zero | 241,840,324,865,949,696 | 59 |
| Split $3\cdot3$ | 80,613,377,197,473,792 | 58 |

The original 60-bit field works for either layout. At the compact prime $220260596132610049$, taking every digit at its negative endpoint makes the unsplit coefficient at zero exceed even the modulus. A centered lift would return the wrong value. In the split layout every coefficient is strictly within the signed range. The narrower field did not materially change elapsed time on this processor.

### Proof of the minimum

All entries are nonnegative. Taking $d_i=-A_{i+1}/(2A_i)$ simultaneously attains every row's absolute maximum. That row sum is

$$
 L_k(A)=\frac14\sum_{i+j\equiv k\bmod D}\frac{A_{i+1}A_{j+1}}{A_{i+j}},
 \qquad 0\le i,j<D .
$$

The divisibility condition extends to all nonnegative indices by periodic scaling. Hence $M^i=A_{Di}\mid A_i^D$. Taking valuations at 2 and 3 gives $B_i\mid A_i$. At $k=0$ every denominator is fixed at 1 or $M$, so $L_0(A)\ge L_0(B)$ with strict inequality if any internal place value changes. It remains to verify that $L_0(B)$ really is the largest row.

### Proof of the row maximum

Write $h=D/2$, $u_i=\lceil in/D\rceil$, $v_i=\lceil i/h\rceil$. For row $k$ factor out $2^{u_{k+2}-u_k}3^{v_{k+2}-v_k}/4$ from the sum. Each residual term is $2^{e_i}3^{f_i}$, where $e_i=u_{i+1}+u_{j+1}-u_{i+j+2}$ and $f_i$ is defined using $v$. Each defect is 0 or 1.

Put $s=(k+2)r\bmod D$ and $z=(i+1)r\bmod D$. Since $r$ is odd, $z$ runs through every residue. If $s>0$, the binary defect is 1 for $0<z<s$. If $s=0$ it is 1 for $z\ne0$. This follows by adding the two fractional parts in the ceilings. Thus $\sum_i2^{e_i}$ equals $D+s-1$ for $s>0$ and $2D-1$ otherwise.

* The binary prefactor exponent is $2b$ or $2b+1$. In the larger case the interval of length $2r/D$ crosses a ceiling jump, so $1\le s\le2r$. Including the binary prefactor, the binary sum is at most $2^{2b+1}(D+2r-1)$ in either case.
* Unless $k=0,h-1,h,D-1$, the ternary prefactor is 1 and each ternary multiplier is at most 3. In rows $h-1,D-1$ the prefactor is 3 and every ternary defect vanishes. All these rows are bounded by $3\cdot2^{2b-1}(D+2r-1)$.
* In rows $0,h$ the ternary prefactor is 3. Only $i=0,h$ have an extra factor of 3, by the same fractional-part test modulo $h$. At $k=0$, $s=2r$, the binary exponent is $2b+1$, and the two affected binary multipliers are 2 and 1 since $r<2r<h+r$. The extra contribution inside the sum is $2(2+1)=6$. This gives $C_*$.
* At $k=h$ the binary prefactor exponent is $2b$ since $2r<D/2$. The sum inside is at most $2D-1+8$, less than $2(D+2r+5)$. This finishes the proof.

For the unsplit basis replace $3^{v_i}$ by $9^{\lceil i/D\rceil}$. Only $k=D-1,0$ have a prefactor of 9. At $D-1$ the defect vanishes. At zero only $i=0$ has an extra 9 and its binary multiplier is 2, contributing $8\cdot2=16$ extra. The same bound for all remaining rows proves the second formula.

There is also a limit on shortening the transform. At $D'=2^{22}$, $A_i\ge M^{i/D'}$ forces $L_0(A)\ge D'M^{2/D'}/4>2^{84}$. This follows term by term because the denominators in row zero are fixed. Halving the transform length cannot fit a 64-bit signed lift in this model.

[Tests](test_weights.py) enumerate every eligible ladder for $n=17,D=8$ and compare both formulas with direct row sums at lengths 8 through 128 for all eligible odd remainders at $b=5$. The proof covers the large case.

## Recovering all coefficients in one field

Find a prime $p=aD+1$ with $a$ odd, $M^a=1\bmod p$ and $p>2C$ for the chosen sufficient bound. The [search](weight_search.cpp) uses a sieve and modular screens. The [checker](weight_fields.py) recursively certifies a generator $g$ by factoring $p-1$, checking $g^{p-1}=1$ and checking $\gcd(g^{(p-1)/q}-1,p)=1$ for each distinct proven prime $q\mid p-1$. These checks force order $p-1$ modulo every prime divisor of $p$, hence prove primality. Only the auxiliary prime is certified this way.

Set $\omega=g^a$ and $\rho=M^{D^{-1}\bmod a}$ in the field. Then $\omega^{D/2}=-1$ and $\rho^D=M$. The weights $W_i=B_i\rho^{-i}$ are periodic modulo $D$. Consequently $W_iW_j/W_k=B_iB_j/B_{i+j}$ whenever $k=i+j\bmod D$. This is the diagonal change of coordinates that gives ordinary cyclic convolution. If $\mathcal F$ is the length-$D$ number-theoretic transform at $\omega$, we obtain

$$
 c\bmod p=W^{-1}\odot\mathcal F^{-1}\left(\mathcal F(W\odot d)^{\odot 2}\right).
$$

Here the products and powers marked $\odot$ are coordinatewise. One forward transform and one inverse suffice. Because $p>2C$, centering the result recovers all integer coefficients exactly. The candidate $N$ need not be prime.

| Auxiliary prime | $\omega$ | $\rho$ | Evidence |
|---:|---:|---:|---|
| 578239208192212993 | 148570783016274094 | 342054736071678166 | [Certificate](results/weight_lucas.json) |
| 220260596132610049 | 139648978634281339 | 1800389625777497 | [Certificate](results/weight_compact_lucas.json) |

The [implementation](mixed_ntt.hpp) fuses adjacent pairs of butterfly layers and keeps inner transforms in blocks. For a constant $w$, the quotient estimate using $\lfloor 2^{64}w/p\rfloor$ is at most one too small for a word-sized argument. This yields a residue below $2p$. Transform values stay below $4p$, intermediate sums below $8p$ and pointwise squares below $16p^2<2^{64}p$. The pointwise Montgomery reduction removes a factor of $2^{64}$, restored in the inverse weights along with the normalization by $D^{-1}$. Each chunk normalizes with zero incoming carry except for the subtraction at slot zero. Then [carry propagation](mixed_radix.hpp) adds each deferred carry at the next chunk, wrapping around modulo $M-1$.

## What the measurements establish

The [GMP control](mixed_radix.hpp) uses a full square followed by a specialized reduction. Writing $x^2=u+2^n(9v+r)$ with $0\le u<2^n$ and $0\le r<9$ gives $x^2\equiv u+2^nr+v\bmod N$. It uses one CPU thread. The parallel kernel uses macOS dispatch with 128 logical chunks at full width. That count describes the work partition. The OS chooses physical workers.

### First 128 steps including setup

The [cold harness](weight_cold.py) starts separate processes, alternates the order and compares the complete GMP binary outputs byte for byte. The hybrid uses GMP for the first 18 small steps, then the exact transform for 110. The search and certificate are redone each time with no cached field. Timing includes process startup, returning the full serialized integer and reading it into Python. The shared harness startup and the final comparison and hashing are outside the timers.

| First | Field search | Hybrid total | GMP total | Ratio |
|---|---:|---:|---:|---:|
| Hybrid | 0.611 s | 4.154 s | 43.548 s | 10.48× |
| GMP | 0.417 s | 3.868 s | 43.575 s | 11.27× |
| Hybrid | 0.427 s | 4.001 s | 43.830 s | 10.95× |

The ratio of the two median totals is **10.89×**. All six outputs were 17,034,985 bytes including the four-byte size header, with SHA-256 `b3cf4fc3f4d121bcd5ce32e103c25d1702b2b23cdf11e47b1c11639093f5e45b`. The [raw observations](results/weight_cold.csv) include certification and parameter-file time. A [separate trial](results/weight_hybrid.csv) with the field already available took 3.428 s versus 43.010 s. A [64-step trial](results/weight_prefix.csv) that used the transform even on the tiny initial inputs took 1.998 s versus 17.086 s. The different lengths preclude attributing the entire difference to switching methods.

### Dense inputs and attribution

Six reproducible random starts, four steps per start, with full residue comparison at the end of each four-step block. Medians exclude table creation, loading and extraction. Repetitions rotate execution order. The 58-bit and floating-point comparisons are separate runs with the same seeded inputs.

| Calculation | Median ms per step | Evidence |
|---|---:|---|
| Single-thread GMP | 401.83 | [Dense results](results/weight_record.csv) |
| Single-thread 60-bit transform | 127.54 | [Dense results](results/weight_record.csv) |
| Parallel 60-bit transform | 30.24 | [Dense results](results/weight_record.csv) |
| Parallel 58-bit transform | 30.31 | [Compact results](results/weight_compact.csv) |
| Experimental Apple vDSP double-precision transform | 100.63 | [Floating results](results/weight_float.csv) |

The 13.29× ratio on dense steps factors into 3.15× for the single-thread implementation versus GMP and 4.22× from parallelizing the exact kernel. Including setup and conversion for just four steps lowers the ratio to 7.81×. The parallel kernel was 3.33× as fast as the [floating control](weight_float.cpp), which in turn beat the serial exact kernel. The floating control used the same split basis with real weights $B_i/M^{i/D}$. All six blocks matched, with peak observed distance from an integer 0.0703125. This observation alone supplies no error guarantee. These comparisons do not isolate the effect of splitting 9 or show an advantage over optimized GPU software.

### Complete smaller tests

All seven complete runs, repeated three times per available implementation, agreed on the entire terminal residue. The [timings](results/weight_full.csv) below include table setup, input, all steps and extraction with a precomputed auxiliary prime. The seed is $V_9(a)$ with the Jacobi symbols $(a+2\mid N)=-1$ and $(a-2\mid N)=1$. As in the [generator proof](GENERATOR.md), if $N$ is prime and $\alpha+\alpha^{-1}=a$, then $\alpha^N=\alpha^{-1}$ and $(1+\alpha)^2=(a+2)\alpha$ forces $\alpha^{(N+1)/2}=-1$. A zero terminal trace conversely forces every prime divisor to be $\pm1\bmod 2^n$, excluding a proper divisor by the size bound. The positive examples also appear in [OEIS A002236](https://oeis.org/A002236).

| $n$ | $a$ | Result | GMP ms | Serial exact ms | Parallel exact ms |
|---:|---:|---|---:|---:|---:|
| 343 | 9 | Prime | 0.030 | 0.039 | — |
| 5893 | 9 | Prime | 9.35 | 10.50 | — |
| 23647 | 11 | Prime | 312.59 | 411.24 | 552.27 |
| 35647 | 11 | Prime | 773.36 | 619.69 | 839.82 |
| 35653 | 9 | Factor 1063 | 769.29 | 620.26 | 845.99 |
| 83413 | 9 | Factor 4127 | 5559.78 | 3022.51 | 2951.34 |
| 83415 | 5 | Prime | 5567.95 | 3021.23 | 2947.56 |

The largest complete test gained **1.89×**. The smallest examples favor GMP. Additional checks cover [640 individual steps](results/weight_checks.csv), [intermediate widths](results/weight_dense.csv) and [four full-width extreme digit patterns](results/weight_stress.csv) in the compact field. For the extreme patterns, both implementations start from the same residue after the test explicitly sets the transform digits.

## Practical limit and next target

At 30.24 ms per step a full test projects to **47.7 days**, before sustained load, error checks and checkpoint overhead. This is an extrapolation. The [earlier GPU benchmark](RANK_TWO.md#direct-150-million-bit-measurement) averaged 6.53 ms at a different, Mersenne modulus. It is a useful scale reference only. This round establishes no speedup over a production GPU program and no new rejection rate. A serious next comparison would implement this same modulus on GPU and check against the exact CPU residues above. A 24-hour test would need at most 0.634 ms per step, about 48 times faster than this CPU implementation. A proof that bypasses most of the chain remains open.

## Reproduction

On macOS with Command Line Tools, Homebrew GMP and Python 3, run the following from the project root. The first group builds and verifies the saved work. Keep the certificate check before using the native kernels, which trust the primality of their supplied fields.

```sh
sh tools/build_cpu.sh
python3 -c "from weight_fields import verify; print(len(verify()), len(verify('weight_compact')))"
python3 weight_optimal.py
python3 weight_summary.py
python3 -m unittest -q
```

To repeat just the three from-scratch comparisons run `python3 weight_cold.py`. To regenerate every round 12 observation run `sh tools/weight_trials.sh` in a copy of the project. It overwrites the round 12 CSV files and field certificates. Timing varies by machine and load. In the benchmark files method 0 is GMP, 1 is serial exact and 2 is parallel exact. In hybrid mode `load_ns` includes the first 18 steps and `steps_ns` covers the remaining 110. For elapsed comparisons use `total_ns`. The compact and ordinary raw timing files both use the kind `dense` for the four-step trials.
