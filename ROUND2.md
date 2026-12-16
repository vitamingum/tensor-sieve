# Testing the 10× goal

15 December 2026 · Apple M4 · local CPU experiments

**The strongest mathematical result is a new use of a recent divisor bound.** A supplied Lucas–Lehmer witness can certify a Mersenne prime using about a quarter of the recurrence. Producing that witness still took the remaining three quarters in our experiments. The [double Mersenne note](DOUBLE.md) gives the proof, its dependency and the measured examples.

| Question | Evidence so far | Decision |
|---|---|---|
| Do the matrix orders reach additional factors? | Three large known factors beyond one P−1 cutoff, all three covered by wider P−1 | Keep as a control |
| Does screening accelerate the search? | Best small combined change saved 3.86% and 3.90% of time after stage 1 | Size-dependent, no extrapolation |
| Can a single transform do multiple Lucas–Lehmer steps? | Two-step fusion stopped at 524,287 bits under both tested digit rules | Preserve the carry after each step |
| Can the individual step be faster? | Moving a subtraction made a shorter transform usable in four 150-million-bit trials, 214.09 to 103.53 ms per CPU step | A 2.07× gain within this CPU prototype, still slower than the earlier Metal benchmark |

None gives a tenfold end-to-end gain. The experiments used no live assignments. Evidence from known factors, experiments on inputs with hidden factors and timings on full-width random residues answer different questions.

## 1. A matrix that can use both neighboring group orders

Write $N=2^p-1$ with $p$ an odd prime, $S$ the cyclic shift on $p$ letters, $L=\operatorname{lcm}(1,\ldots,B_1)$ and

$$
A_a=\begin{pmatrix}a&-1\\1&0\end{pmatrix},\qquad V_j(a)=\operatorname{tr}(A_a^j).
$$

Instead of the scalar $2I-S$ in the [original cyclic calculation](RESEARCH.md), use

$$
K=A_a^{2L}\otimes I_p-I_2\otimes S,\qquad
\det K=\det(A_a^{2pL}-I_2)=2-V_{2pL}(a).
$$

Eliminating the cycle variables using the identity blocks leaves $2p-2$ unit pivots and the last two-dimensional block. If $q\mid N$ and $q\nmid a^2-4$, the eigenvalues are $\alpha,\alpha^{-1}$. Frobenius either fixes each or swaps them, so the order divides $q-1$ or $q+1$. The determinant vanishes modulo $q$ exactly when the order divides $2pL$.

This reproduces a Lucas-sequence factoring technique, with a Mersenne-specific multiplier. See [Williams P+1 in Kruppa's thesis](https://docnum.univ-lorraine.fr/public/SCD_T_2010_0054_KRUPPA.pdf#page=86) and [the PRPLL P−1 notes](https://github.com/gwoltman/gpuowl/blob/1f58cbc624bc8659f01ee556398bf164f32a500d/docs/pm1.md). The ordinary Mersenne condition $2p\mid q-1$ helps only the split side. In the other case $\gcd(p,q+1)=1$. The added factor $p$ then buys no extra coverage.

The determinant can exaggerate independence. Put $j=pL$. The last block factors as

$$
A^{2j}-I=A^j(A-A^{-1})U_j,\qquad
U_j=\frac{\alpha^j-\alpha^{-j}}{\alpha-\alpha^{-1}}.
$$

Here $U_j$ is an integer by the recurrence with starting values 0 and 1. Both matrix factors on the right are units at a good $q$, so the two nontrivial local elementary divisors have the **same** valuation. They provide one scalar test. The [implementation](matrix_screen.py) uses doubling, the trace recurrence and a GCD. Only a proper divisor justifies a rejection.

### Replay on known large factors

The [PrimeNet report](https://www.mersenne.org/report_factors/?exp_lo=148000000&exp_hi=152000000&fac_len=24&txt=1) queried on 15 December returned its first 1,000 rows. The [frozen pairs](data/primenet_148m.csv) span 986 distinct exponents from 148,000,553 to 148,754,257. The report was capped, so this does not cover the requested range uniformly. The list is selected for factors that previous searches found. Smooth orders can be heavily overrepresented. Multiple factors may belong to one candidate.

[replay.py](replay.py) verifies the exponent, recursive Lucas primality certificates for $q$ and all auxiliary factors, and $2^p\bmod q=1$. We impose a hypothetical trial-factor cutoff of $2^{78}$, retaining 735 **factors**. For each order bound $h=q\pm1$ use $g=\gcd(h,2pL)$. Stage 1 tests exponent $g$. Idealized stage 2 permits one extra prime $r\mid h/g$ through $B_2$, testing $gr$. This includes residual prime powers with small base. A real stage 2 can skip or gain other orders. A hit modulo a known factor need not be a proper GCD against the entire $N$.

| $B_1$ | $B_2$ | Base 3 hits | Misses | Added by 8 other bases | Added by traces 3–10 | Added by multiplying stage 1 exponent by 900 |
|---:|---:|---:|---:|---:|---:|---:|
| 500,000 | 15,000,000 | 466 | 269 | 0 | 1 | 0 |
| 2,000,000 | 35,000,000 | 600 | 135 | 0 | 3 | 0 |
| 2,000,000 | 100,000,000 | 708 | 27 | 0 | 0 | 0 |

Each added column starts from the unmodified base-3 misses. The widest cutoff and the factor 900 were explored after looking at the earlier outcomes. The two 500-row halves are descriptive. There is no inferred probability for untested exponents. [Full replay](results/replay.csv) records 0 for a miss and 1 or 2 for the stage, with negative entries indicating the $q+1$ case.

At the middle bounds, trace 4 alone covers all three additional factors. Each has a prime in the residual base-3 order between 35 and 100 million. [An independent sieve check](test_round2.py) reconstructs $2pL$ modulo $q^2-1$ for each.

| $p$ | Previously reported $q$ | Extra multiplier for trace 4 | Residual base-3 order |
|---:|---:|---:|---:|
| 148196519 | 1732428699160204406968231 | 1 | 91374977 |
| 148451099 | 23515344858165946357160153 | 34277987 | 81171767 |
| 148729129 | 2805805765118931595504721 | 8588291 | 90339427 |

### Blind integer arithmetic and cost

[blind.cpp](blind.cpp) gets no factors as input. Of 1,336 prime exponents from 4,097 to 16,384, trial factoring to 65,536 rejected 129, base-3 P−1 with $B_1=31$ another 381, and a paired stage 2 another 124. Put $x=3^{2pL}\bmod N$. The paired grid compares $V_{30i}(v)$ and $V_j(v)$ with $v=x+x^{-1}$, $1\le i\le16$, $j\in\{1,7,11,13\}$. A zero over a field covers order dividing $30i+j$ or $30i-j$. This differs from the first report's quadratic grid. The matrix version uses $v=V_{2pL}(4)$.

All 702 survivors were timed for a full base-3 probable-prime test. Their five passes were independently confirmed by Lucas–Lehmer. Every reported factor is checked exactly. Compare alternatives after common screening. If the baseline PRP time is $T$, added cost $C$, and PRP time avoided $U$, speedup is $T/(T+C-U)$. **10× requires $U/T\ge0.9+C/T$**, weighting by actual processing time.

| Added method | Hits | First cost | First time avoided | Time saved in runs 1 and 2 |
|---|---:|---:|---:|---:|
| Trace 4 and 16 rows | 3 | 0.626 s | 0.048 s | −2.09%, −2.07% |
| Continue base 3 for 32 rows | 29 | 0.502 s | 0.897 s | 1.43%, 1.45% |

Baseline PRP costs were 27.62 and 28.06 seconds. At the observed cost, the matrix would have needed to eliminate over 92% of PRP work. [Run 1](results/blind.csv) and [run 2](results/blind2.csv) have the same factors.

All three trace hits were split. At $p=6101,7591,9733$ the base-3 residual orders were $3,5,9$. The paired grid explicitly avoids multiples of 2, 3 and 5. A cheap way to restore them is to replace $x$ by $x^{30^2}$, check a GCD, then continue the grid. This is ordinary extra prime-power coverage. The choice was informed by the pilot.

We retimed all 826 stage-1 survivors, including setup, inversions, GCDs and the PRPs that would remain. Times exclude the identical earlier trial factoring and stage 1. These are simulated totals from individually timed components.

| Alternative starting at $x$ | Rejections | Total seconds, first run | Savings vs 16 rows, runs 1 and 2 |
|---|---:|---:|---:|
| Original 16 rows | 124 | 28.894 | Reference |
| $x^{900}$ GCD only | 18 | 32.902 | −13.87%, −13.80% |
| $x^{900}$ GCD and 16 rows | 148 | 28.149 | 2.58%, 2.59% |
| $x^{900}$ GCD and 48 rows | 177 | 27.778 | 3.86%, 3.90% |

[First run](results/powers.csv) · [repeat](results/powers2.csv). The combined gain includes the larger grid. The fixed 16-row comparison isolates the exponent change. At the large replay bounds, the same change added zero factors in the idealized model.

We then tested a fresh interval of prime exponents, 16,385 to 32,768, on all 885 survivors of the original common filters. This experiment times only the added screens. Cost per hit charges all misses to the method.

| Additional screen | Verified rejections | First total | Milliseconds per hit |
|---|---:|---:|---:|
| Trace 4 plus its grid | 2 | 2.728 s | 1,364 |
| Extend P−1 by 32 rows | 45 | 2.161 s | 48.0 |
| $x^{30}$ GCD | 10 | 0.248 s | 24.8 |
| $x^{900}$ GCD | 19 | 0.302 s | 15.9 |

[Fresh interval](results/holdout.csv) · [repeat](results/holdout2.csv). The two matrix hits were again split. Neither was caught by the $900$ check. The latter's cost per hit was about a third of the wider P−1 cost, with fewer total hits. The very large ratio against the weak matrix method cannot be interpreted as search acceleration. There were no PRP timings on this fresh interval.

## 2. Can the transform carry several steps?

The [CPU prototype](transform.cpp) implements a real discrete weighted transform using [vDSP's real FFT conventions](https://developer.apple.com/library/archive/documentation/Performance/Conceptual/vDSP_Programming_Guide/UsingFourierTransforms/UsingFourierTransforms.html). Weighted convolution is established Mersenne arithmetic. See [Thall's description](https://andrewthall.org/papers/gpuMersenne2011MKII.pdf#page=1). We tried iterating $z\mapsto z^2-2$ in the transform domain before a single inverse transform and carry.

### The actual ring and the tensor score

Take a power of two $2\le n<p$ for the digit count. Write $e_i=\lceil ip/n\rceil$, $b_i=e_{i+1}-e_i$, $r_i=ne_i-pi$. The $r_i$ permute $0,\ldots,n-1$ because $p$ is odd. In

$$
R=\mathbb Z[u]/(u^n-2),\qquad X_i=u^{r_i},\qquad h=u^p-1,
$$

the $X_i$ are an integral basis. Their products are $X_{i+j\bmod n}$ times either 1 or 2 according to whether $r_i+r_j$ crosses $n$. This is exactly the weighted cyclic product with weights $w_i=2^{r_i/n}$, evaluated at the complex roots $2^{1/n}\exp(2\pi\mathrm i j/n)$. Permuting the frequency bins by $-p$ makes it the ordinary cyclic FFT of the weighted digits.

Every carry is a multiple of one element, including the wrap from last word to first.

$$
2^{b_i}X_i-X_{i+1}=(u^p-1)X_{i+1}.
$$

These $n$ columns span $hR$ since the shifted $X_i$ also form a basis. Their matrix is diagonal minus a cyclic shift, of determinant $\prod_i2^{b_i}-1=N$. The map sending $u$ to $2^{n^{-1}\bmod p}$ modulo $N$ satisfies $u^n=2$ and $u^p=1$, and sends $X_i$ to $2^{e_i}$. It is onto, and the index computation gives

$$
R/hR\simeq\mathbb Z/N\mathbb Z.
$$

**Implication for projections.** Any additive map that ignores every carry factors through this cyclic quotient. If its target is killed by $m$, its image is killed by $\gcd(m,N)$. A nonzero projection with $1<m<N$ would therefore already give a proper factor via that GCD. This restricts exact, independent small-modulus projections. It leaves room for checks that track the carries, random error checks, and nonlinear methods.

Let $T$ be multiplication in $R$ and $T_h$ its output twisted by $h$. Use the local functionals and loss $G$ from [the earlier note, §2](RESEARCH.md), based on [the ERH manuscript, §§4.2–4.3](https://4unitmaths.com/erh-openai.pdf#page=28). For width $w>0$ at three distinct placements, normalization one and base-two logs,

$$
G(T_h)-G(T)=\sum_{q\mid N} w\log_2\frac{n}{n-1+q^{-v_q(N)/w}} .
$$

The bit-convolution result thus extends to a mixed-radix transform with $n$ words. The new dimension changes the scale of the score. The unknown local prime powers are still needed. The output twist preserves the geometric functional by rational invertibility, and preserves all local values away from $q\mid N$ by integral invertibility at those primes.

### Why the local formula survives a field extension

This argument also handles the polynomial in the [primality witness](DOUBLE.md). Let $R=\mathbb Z[u]/(g)$ for a monic polynomial of degree $n$, separable modulo a fixed $q$. Let multiplication by $h$ have nonzero determinant and let $h$ vanish at at most one root of $g$ modulo $q$ in an algebraic closure. Write $v=v_q(\det m_h)$. We show for **each** admissible local functional $P_q$, with $F=2^{P_q/w}$,

$$
F(T)=n,\qquad F(T_h)=n-1+q^{-v/w}.
$$

Take a finite splitting field of $g$ over $\mathbb F_q$ of degree $d$. Lift a monic irreducible defining polynomial for this field to the integers. Call the resulting free rank-$d$ ring $E$, and its multiplication tensor $\Gamma$. Work modulo $q^m$, $m>v$. Simple roots lift uniquely in $E/q^m E$ by successive derivative corrections. Their pairwise differences are units. The Chinese remainder map splits the tensor product algebra $R\otimes E$ into $n$ copies of $E$ modulo $q^m$. Its multiplication is the tensor product $T\otimes\Gamma$ in grouped legs.

On the twisted output, every multiplier $h(\zeta)$ is a unit except possibly one. The determinant of multiplication on the $n$-dimensional algebra, after scalar extension, equals the product of these multipliers. Thus the exceptional multiplier is $q^v$ times a unit. Absorb all unit parts by output changes. We now have direct sums of $n$ copies of $\Gamma$, with one scaled by $q^v$ in the twisted case.

To pass to local functionals over the rationals, lift the modular basis changes, including the dual input changes, to integer matrices with determinant prime to $q$. These preserve $P_q$. The two descriptions agree up to $q^m$ times an integral tensor. Folding direct sums gives the triangle inequality for $F$, so the discrepancy in $F$ is bounded by $q^{-m/w}(nd)^3$ by separating entries. Send $m$ to infinity with $d$ fixed. Multiplicativity lets us divide through by $F(\Gamma)>0$. This proves both formulas without assuming that a rational functional is automatically invariant under extension of scalars.

In the digit ring $q\mid N$ is odd and $q\nmid n$. The simultaneous requirements $u^n=2$ and $u^p=1$ select precisely the single root above. Other roots can require an extension. For $p=11,n=8,q=23$ only two of eight roots of $u^8-2$ lie in the base field. [The tests](test_round2.py) enumerate all eight in $\mathbb F_{23^2}$ and find just one annihilated by $h$.

### Why fusion runs out of range

After $k$ fused steps the polynomial has degree $2^k$. In an arithmetic circuit with binary multiplication and linear operations on a symbolic input, depth $k$ is necessary because degree at most doubles per layer. This is a bound for this polynomial, with no lower bound claimed for fixed seeds or other primality tests.

There is also a coefficient-size problem. In the centered digit box choose $a_i=-2^{b_i-1}$. At the positive real root, using $2^{b_i}w_i=2^{p/n}w_{i+1}$,

$$
|x|=\left|\sum_i a_iw_i\right|
\ge n2^{p/n}/2\ge (e\ln 2/2)p .
$$

The last inequality minimizes $2^t/t$. For $|x|\ge2$, induction gives $|f^{\circ k}(x)|\ge(|x|-1)^{2^k}+1$. If the unrecarried result has coefficients $c_i$ in the digit basis, the weights are below 2, so

$$
\max_i|c_i|\ge
\frac{((e\ln 2/2)p-1)^{2^k}+1}{2p}.
$$

At $p=150000001$ this forces at least 81 magnitude bits somewhere for two fused steps, 189 for three, and 27,696 for ten. This is a worst-case range requirement for raw coefficients on the digit box. It neither proves that LL from 4 reaches these inputs nor gives a universal lower bound on floating-point precision. It explains why postponing all carries is costly even with many tiny words.

### Measurements and a correctness failure

[Standard digits](results/transform.csv) always use the negative endpoint at a tie. [Centered ties](results/center.csv) choose the even carry quotient. Each row records an exact GMP reference and a transform trial. The word count is the next power of two at or above $p/b$, using $b=16,5,2$ for batches of 1, 2, 3 respectively. These are exploratory budgets. Tests use four repetitions, alternate timing order, and compare **all bits of the final residue**. Setup and conversion are outside the timers. A guard stops if a raw coefficient has magnitude at least $2^{52}$ or the peak distance to nearest integer reaches 0.25. A guard stop yields no timing claim.

| $p$ | Input and steps per run | One-step µs/step | Two-step µs/step | Two-step outcome with centered ties |
|---:|---|---:|---:|---|
| 19,937 | Full LL, 19,935 | 5.95 | 8.05 | Matched |
| 19,949 | Full LL, 19,947 | 5.98 | 8.08 | Matched |
| 131,071 | Random residue, 128 | 35.70 | 100.07 | Matched |
| 262,147 | Random residue, 128 | 198.62 | 224.72 | Matched |
| 524,287 | Random residue, 32 | 201.02 | Guard | Guard |
| 4,194,301 | Random residue, 32 | 2,235.02 | Guard | Guard |

Timings are medians for standard digits. At 521 and 1,279 bits, three-step fusion failed the guards with standard ties. Centering fixed both full calculations, but at 1,279 bits it took 2.16 µs per step versus 0.70 for the centered one-step transform. The fused prototype subtracts 2 in frequency space. Different budgets or exact transforms could change outcomes.

**A genuine numerical trap at 150,000,001 bits.** Four deterministic full-width random starting residues were each advanced four LL steps per layout. The exponent is the earlier known composite benchmark. These are short arithmetic checks.

| Where the last 2 is subtracted | Real words | Exact final matches | Median CPU ms/step |
|---|---:|---:|---:|
| Frequency bins | 16,777,216 | 4/4 | 220.29 |
| Frequency bins | 8,388,608 | 0/4 | Invalid |
| Initial integer carry | 16,777,216 | 4/4 | 214.09 |
| Initial integer carry | 8,388,608 | 4/4 | 103.53 |

In the [failed run](results/large.csv) every peak was below 0.20. Yet the [first-step diagnostic](results/diagnose.csv) found **exactly +1** on every input. Floating-point spacing at large spectral squares can swallow a subtraction of 2. In exact arithmetic subtracting 2 from every bin is identical to subtracting 2 in coefficient zero. Doing it in the first integer carry after inversion avoids that loss. The [corrected run](results/late.csv) matched every comparison. The 2.07× ratio compares the two corrected CPU layouts. Time per step on the prior Metal PRP benchmark was 7.154 ms, a different kernel and recurrence. No production-safety claim follows from four short trials.

## Reproduction

Run from the project root. Verification of saved results uses only Python 3.10+ standard library. The full sample is included. Its certificates can optionally be regenerated with GNU factor via [tools/certify_sample.py](tools/certify_sample.py). The timed experiments need C++17 and GMP. The transform experiment also requires Apple Accelerate. Redirection below writes to the build directory.

~~~sh
python3 -m unittest -v
python3 verify.py
python3 audit_round2.py
python3 double.py --double
mkdir -p build
python3 replay.py > build/replay.csv
python3 replay.py --summary < build/replay.csv
sh tools/build_cpu.sh
build/blind > build/blind.csv
build/blind --powers > build/powers.csv
build/blind --holdout > build/holdout.csv
sh tools/build_transform.sh
build/transform > build/transform.csv
build/transform --center > build/center.csv
build/transform --early > build/large.csv
build/transform --late > build/late.csv
build/transform --diagnose > build/diagnose.csv
~~~

The early run intentionally reproduces a failed configuration. CPU rounding behavior, timings and guard outcomes can vary. Verify every use of the experimental transform against exact arithmetic.
