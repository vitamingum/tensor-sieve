# Ten Lucas steps with one return to integer digits

15 December 2026 · Apple M4 · [Ten-step implementation](deep_fusion.cpp) · [Tests](test_fusion.py) · [Measurements](results/deep_trials.csv)

## What we learned

The 41,024,322-digit number $N=9\cdot2^{136279843}-1$ remains unclassified. One way to decide primality is to start at $345946302$ and repeat $x\mapsto x^2-2\bmod N$ exactly 136,279,841 times, testing for zero at the end. See the [proof](GENERATOR.md#why-exactly-the-primes-survive).

The [last round](WEIGHTED.md) sped up an individual step compared with single-thread GMP. This time I compared against that faster implementation. I grouped the final ten steps **of the 128-step experiment**, starting at $x_{118}$. Each auxiliary calculation transformed its digits once, iterated ten times on individual field elements, and inverted once. I reconstructed the integer just once after all ten steps. Both methods returned the same full 17,034,985-byte GMP serialization including its header. The block took **54.96 s versus 0.323 s** in the matched control. There is no new elapsed-time record.

The saving was nine intermediate returns to ordinary digits. Ten dependent scalar squarings per transformed coordinate remain. The data needed to recover the correct integer grows very quickly. For the block starting at $x_{118}$ I get a lower bound of **715 fields** of at most 60 bits each in this layout. The implementation used 1,010 to guarantee correctness on every input. The worst-case minimum is at least 935 under the assumptions below.

**Decision.** Keep the one-step method for speed. A promising next question is whether an algebraic test can extract a necessary condition for primality directly from the transformed values. The test would need to distinguish a true congruence modulo $N$ from the auxiliary computations. Merely finding a zero in one auxiliary field would be insufficient. The lower bounds here cover reconstruction of all coefficients and leave that narrower question open.

## 1. Matched results

The two layouts both use the [integral multiplication tensor](WEIGHTED.md#the-multiplication-tensor) with $M=N+1$,
$$
 B_i=2^{\lceil in/D\rceil}3^{\lceil 2i/D\rceil},\qquad
 T_{ijh}=[i+j\equiv h\bmod D]B_i B_j/B_{i+j}.
$$
Write $F_0(X)=X$, $F_{s+1}(X)=F_s(X)^2-2$. A carry normalizes a large coefficient into its digit range by sending a quotient to the next position. Delaying these carries preserves the result after final evaluation modulo $N$ because $B_{i+D}=M B_i$.

### Two steps at a time

The [paired kernel](fused_pair.hpp) uses $D=2^{23}$ and a [rigorously motivated numerical guard](fourth_guard.hpp) described below. It checks the input, computes $F_2$ in two fields, centers the coefficients using the Chinese remainder theorem (CRT) and normalizes once. When the bound fails, it does two ordinary exact steps. The control uses the first of the same two primes in the usual one-step kernel. Fields were precomputed for both methods.

| Experiment | Fused | One step at a time | Scope |
|---|---:|---:|---|
| [From the public seed](results/pair_seed.csv) | 4.316 s | 3.461 s | 18 small GMP steps, then 55 pairs or 110 ordinary steps. Includes table construction, input and extraction |
| [Six dense starts](results/pair_record.csv) | 150.04 ms | 121.81 ms | Median per four steps, excluding setup and conversion |
| [Complete known prime at $n=83415$](results/pair_full.csv) | 3.858 s | 3.036 s | 83,413 steps including setup and conversion |

All 55 pairs passed the guard, with the largest upper bound at 47.84% of the permitted range. Of the fused loop's 4.126 s, the guard used 0.642 s, modular transforms 3.183 s, and reconstruction plus carry 0.300 s. Even removing the measured guard time leaves 3.483 s versus the control loop's 3.375 s. This subtraction is an estimate of the remaining work, not a separate benchmark.

All seven complete smaller tests, twelve [intermediate-width trials](results/pair_dense.csv) and six dense record-width trials agreed with exact GMP. The [96 stress tests](results/pair_stress.csv) triggered 17 fallbacks. For all 17, forcibly ignoring the bound in a separate negative control gave the wrong final residue. All 96 guarded answers matched GMP. The 55 successful pairs do not justify disabling the guard.

### Longer blocks with an unconditional coefficient bound

The [deep kernel](deep_fusion.cpp) uses $D=2^{22}$ and processes fields successively on the same computer. Its input comes from ordinary steps 0 through $128-s$. Both paths then evaluate $s$ steps. Each row is one timed block, including the extra layout conversion, all per-field tables, recombination and the final reduction. The ordinary control reuses the one-step tables already used to generate the prefix. Both block timers exclude the shared prefix, offline field search and certification, and the final comparison. The [raw file](results/deep_trials.csv) also gives the entire process time including the prefix and control.

| $s$ | Fields needed at least for this input | Worst-case lower bound | Used | Block | Ordinary | Time ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 3 | 4 | 4 | 0.214 s | 0.063 s | 3.39× |
| 4 | 11 | 15 | 16 | 0.789 s | 0.129 s | 6.13× |
| 7 | 90 | 117 | 127 | 6.392 s | 0.230 s | 27.85× |
| 10 | 715 | 935 | 1,010 | 54.963 s | 0.323 s | 170.36× |

The [search](results/deep_search.csv) for the 1,024 available fields took 173.076 s, and generating and verifying the [field certificates](results/deep_lucas.json) took 0.222 s. These costs can be shared across blocks at this width. Adding both to the ten-step timing gives roughly 228 s from its input. The ten-step block spent 27.93 s preparing fields and 23.37 s in transforms and scalar iterations. Even transforming alone exceeded the entire control by more than 70 times. Storing all per-field tables simultaneously would have a substantial space cost. There is no measured claim about thousands of simultaneous devices.

Every large trial checked equality against the complete ordinary result before emitting the integer. Its SHA-256 matched the [independently timed GMP results](results/weight_cold.csv) from the previous round. At $n=343$ every [block length from one to ten](results/deep_small_trials.csv) also matched a separate Python integer calculation. These are tests of arithmetic. The 128th residue has no primality interpretation on its own.

## 2. How to combine many fields without storing every array

The ordinary and fine inputs have centered digits. Group adjacent fine digits as $d_i=d'_{2i}+R'_{2i}d'_{2i+1}$ with $R'_j=B'_{j+1}/B'_j$. The two slot values reproduce the same integer with the coarser basis. For $b=\lceil n/D\rceil$ the magnitude is bounded by $C_0=2^{b+1}$, since $R'_{2i}R'_{2i+1}\le3\cdot2^b$ and $R'_{2i}\le3\cdot2^{\lceil b/2\rceil}$ at these widths. Each square coefficient combines $D$ products with factors at most 6. Thus
$$
 C_{j+1}=6D C_j^2+2
$$
is sufficient at every level. Use distinct proven primes $p_j$ with product $P>4C_s$. At depth ten the product has 59,978 bits. In each field the [weighted transform](WEIGHTED.md#recovering-all-coefficients-in-one-field) is a homomorphism from this tensor product law to coordinatewise multiplication. A constant transforms to that constant in every coordinate. This follows from $B_0=1$. The pointwise subtraction must use the current Montgomery scale. After $h$ squares the scale is $(2^{64})^{-(2^h-1)}$ modulo $p_j$, which the code corrects before reconstruction.

For a raw signed coefficient $c_i$, put $P_j=P/p_j$ and $u_{ji}=c_iP_j^{-1}\bmod p_j$ in $[0,p_j)$. Then
$$
 c_i=\sum_j P_j u_{ji}-P h_i,\qquad
 h_i=\operatorname{nearest}\left(\sum_j u_{ji}/p_j\right).
$$
The fractional displacement from the correct integer is $|c_i|/P<1/4$. The kernel accumulates the integers
$$
 \left\lfloor u_{ji}\lfloor2^{112}/p_j\rfloor/2^{64}\right\rfloor.
$$
After dividing by $2^{48}$ the error per term is less than $2/2^{48}$, using $u_{ji}<2^{60}$. Even 2,048 terms give error below $2^{-36}$ and the accumulator fits in 64 bits. Adding $2^{47}$ before shifting by 48 therefore gives the exact quotient $h_i$. This is an application of the [explicit Chinese remainder theorem of Bernstein and Sorenson](https://cr.yp.to/antiforgery/meecrt-20060914-ams.pdf).

The important memory saving comes from swapping the two linear sums. Pack $U_j=\sum_i u_{ji}B_i$ in pieces and combine nodes $(A,U),(B,V)$ as $(AB,BU+AV)$. Only one pending node is needed per tree level. Subtract $P\sum_i h_iB_i$, join the pieces and reduce modulo $N$. The kernel never allocates the 31.56 GiB table of 1,010 by $2^{22}$ 64-bit residues. This is an avoided allocation, not a measurement of peak RAM.

## 3. Three limits on delayed carries

These arguments concern lifting every coefficient independently by centering a residue modulo a common $P$. They give a capacity requirement, not an elapsed-time lower bound for primality testing. They do not cover extracting an invariant without the coefficients, recovering a vector through extra side information, or inserting intermediate reductions. These are working proofs with no priority claim, formal verification or peer review.

### A bound for the exact input we used

Let $\theta=M^{1/D}$ be positive, $W_i=B_i/\theta^i\in[1,6)$ and $a_i=W_i d_i$. Over the complex numbers the weighted multiplication tensor is cyclic convolution. For an unnormalized discrete Fourier transform $X$ of $a$, the weighted output vector $W_i c_i$ has transform $F_s(X_t)$. Put $k=2^s$ and $E=\sum d_i^2$.

For complex $z$, write $z=v+v^{-1}$, choosing the larger-modulus quadratic root. Then $F_s(z)=v^k+v^{-k}$. Allowing for cancellation and using $|v|\ge1$ gives
$$
 |F_s(z)|+1\ge |v|^k\ge (|z|-1)_+^k .
$$
Taking root-mean-square norms, the triangle inequality and monotonicity of power means give
$$
 \operatorname{rms}(F_s(X))+1
 \ge \|( |X|-1)_+\|_{2k}^{k}
 \ge(\operatorname{rms}(X)-1)_+^k .
$$
The norms here use uniform probability on the $D$ coordinates. Parseval gives $\operatorname{rms}(X)\ge\sqrt E$ and $\operatorname{rms}(F_s(X))\le6\sqrt D\,\max |c_i|$. Thus
$$
 P>2\max|c_i|\ge\frac{2((\sqrt E-1)_+^k-1)}{6\sqrt D}.
$$
The integer checker rounds the square root in the numerator down and the denominator up. The [recorded energies](results/fusion_energy.csv) are from a separate ordinary calculation. At step 118 the paired-digit sum of squares is 15,966,432,521,048,807,813,759,151. At every even step from 18 through 126 the fine layout needs at least two 60-bit fields for two more steps. This matches the field count of the successful guarded method. At step 118 the coarser ten-step bound gives 715.

The centered fine digits are unique except at the two endpoint strings of the digit interval. The interval has $M$ consecutive values and the modulus is $M-1$. Each endpoint has all magnitudes at least $2^{15}-1$ at this width. The measured energies at the relevant inputs exclude those strings. Grouping the fine digits deterministically gives the same coarse input as the benchmark.

### A worst-case bound at the tested transform length

Take any positive place values $A_i$ with $A_0=1$, $A_{i+D}=MA_i$, even integer radices and integral tensor constants $A_iA_j/A_{i+j}$. Then $M^i\mid A_i^D$, so $B_i\mid A_i$. Let $L=\sum_{i<D}A_i/\theta^i$. At the negative digit endpoints $d_i=-A_{i+1}/(2A_i)$ the real character takes the value $-\theta L/2$. Since this is a real input of magnitude at least 2 and $k$ is even, the two terms $v^k,v^{-k}$ are positive. Therefore
$$
 P>2(\theta L/2-1)^k/L .
$$
The right side increases with $L$. By the arithmetic-geometric mean inequality and the two ceiling permutations,
$$
 L/D\ge2^{(D-1)/(2D)}3^{(D/2-1)/D}>12/5
$$
for our $D=2^{22}$. Also $\theta>(7/5)2^{32}$. Substitution using [integer inequalities](fusion_bounds.py) gives at least 935 fields below $2^{60}$ for a ten-step worst-case guarantee. This result uses the usual centered digit box for each layout. For the grouped encoding take every fine digit at its negative endpoint. The grouped digit then equals the coarse negative endpoint minus $R'_{2i}/2$, increasing the magnitude of the real character. The bound holds for the implementation's own legal input box as well.

### A dimension-independent bound in a number field

There is a broader reason to avoid simply changing bases. Work in a degree-$D$ number field with any basis $e_i$ of algebraic integers and independent digit intervals of $R_i\ge2$ consecutive integers, with $D\ge16$. Put $V=\prod R_i\ge M$ and $\eta=V^{1/D}\ge2$. Compute $F_s$ in the field before lifting the resulting basis coefficients with one common symmetric range. If this works for **every** digit vector, then
$$
 \boxed{D\log_2 P>(2^s-1)\log_2 V.}
$$

For each $i$ the absolute norm of the nonzero algebraic integer $e_i$ is at least 1. Averaging over all embeddings gives mean $|\sigma(e_i)|\ge1$. Hence for some embedding, $U=\sum R_i|\sigma(e_i)|\ge\sum R_i\ge D\eta$. The width of the digit box projected in a direction is the sum of the individual widths. Averaging over angles gives width $(2/\pi)\sum(R_i-1)|\sigma(e_i)|\ge U/\pi$. One extreme point therefore maps to $|z|\ge U/(2\pi)$. Since $\sum|\sigma(e_i)|\le U/2$, the complex inequality above implies
$$
 P>\frac4U\big[(U/(2\pi)-1)^k-1\big].
$$
This increases for $U\ge D\eta\ge32$. At $U=D\eta$, $D/(2\pi)-1/\eta>D/8$ because $1/(2\pi)>7/44$. For $k\ge4$ the simple bound $4[(D/8)^k-1/2^k]>D$ already suffices. For $k=2$ one may instead use $|F_1(z)|\ge |z|^2-2$, giving $4[(7D/44)^2-1/2]>D$ at 16 and above. This proves $P>\eta^{k-1}$ as claimed.

The tested basis belongs to this setting. The polynomial $X^D-M$ has degree $D$ over the rationals since the valuation at 2 of $M$ is odd and $D$ is a power of two. Indeed taking norms of $\theta^D=M$ forces $D$ to divide the field degree. The basis $e_i=B_i\theta^{-i}$ has integral $D$th powers and the required product law. For ten steps at record size, even the broader bound requires at least **2,323,571,375 scalar residues** when every modulus has at most 60 bits and one residue is kept per field per coordinate. This counts the total coordinates across fields. Streaming changes the simultaneous storage footprint.

## 4. Checking when two fields suffice for a pair

Let $C$ be the bound on the first square from [round 12](WEIGHTED.md). Before the final subtraction, the tensor gives $x^4-4x^2$. A sufficient, input-independent bound including the final constant is $6DC^2+4C+2$. The paired kernel uses that if it already fits. Otherwise, the weighted transform gives the sharper bound
$$
 \max_i |c_i|\le D^{-1}\sum_t|X_t|^4+4C+2
$$
since each real weight $W_i\ge1$. We can bound this fourth moment without a full fourth-power evaluation.

Put $D=K m$, $K=\max(8,D/2^{15})$ on these power-of-two layouts. Group the real weighted digits by their index modulo $K$ and transform each group with a length-$m$ Fourier transform $Y_h(t)$. At fixed $t$ the $K$ full frequencies $t+um$ are a $K$-point Fourier transform of the $Y_h(t)$ multiplied by phases. If $S_t=\sum_h|Y_h(t)|^2$, each full squared magnitude is at most $K S_t$ and their sum is exactly $K S_t$. Therefore the fourth moment is bounded by $(K/m)\sum S_t^2$. To process two real groups together, let $A_t=\sum_j |Y_{2j}(t)+iY_{2j+1}(t)|^2$. Real input gives $S_t=(A_t+A_{-t})/2$, hence $\sum S_t^2\le\sum A_t^2$.

### Numerical assumptions of this guard

Only this optional guard uses floating-point estimates. The deep implementation uses the integer range bound. The paired implementation assumes IEEE binary64 with round-to-nearest, correctly rounded basic operations and square root, without unsafe algebraic reassociation. It adds 8,192 to each absolute component before squaring and multiplies the resulting bound by 1.01. The following conservative error budget explains those margins.

* Weights are products of dyadic powers of 2 and 3 computed by repeated square roots and products. Each chain of at most 23 square roots leaves at most 0.51 times the previous relative error near 1, so the error stays below $2^{-50}$. Each weight uses at most 46 factors. The weighted input has relative error below $2^{-40}$ on nonzero components. A packed pair has magnitude below $2^{28}$ since $W_i<6$, the maximum digit is $3\cdot2^{23}$, and $6\sqrt2\cdot3\cdot2^{23}<2^{28}$.
* The phase construction starts at $(0,1)$ and halves angles using $c'=\sqrt{(1+c)/2}$ and $s'=s/(2c')$. On $0\le c\le1$ the cosine update has derivative below 0.36, with rounding error below $2^{-50}$ per update. The propagated cosine error stays below $2^{-49}$. Since $c'\ge1/\sqrt2$, the sine error grows by at most $2^{-46}$ per update over at most 15 updates. Forming each phase from at most 15 such factors keeps absolute complex error below $2^{-36}$, including the rounded complex products.
* At stage $j$ normalize absolute error by $2^{28+j}$. A butterfly introduces at most $2^{-35}$ times one plus the previous normalized error, in addition to propagating that error. This follows from the phase error above and the triangle inequality on two complex inputs, with at most eight rounded scalar operations per output. Over 15 stages the normalized error stays below $2^{-30}$. Each component then has absolute error below $2^{28+15-30}=8192$. The nonnegative sums and products, comparison scale and input conversion have far less than 1% relative error, even allowing 65,536 successive binary64 roundings. The kernel takes the fallback whenever the computed ratio fails the strict comparison with 1. There is no claim of machine-checked floating-point verification.

## Reproduction

On macOS with Command Line Tools, Homebrew GMP and Python 3, run the following in the project root.

```sh
sh tools/build_cpu.sh
python3 fusion_study.py
python3 fusion_bounds.py
python3 -m unittest -q
```

The default report verifies the saved auxiliary fields. To regenerate the experiments, run `sh tools/fusion_trials.sh` in a copy of the project. This repeats both searches and rewrites round 13 data. The independent [prime-length experiment](RUNGS.md) has its own script. No external assignment, submission or paid hardware was used.
