# One Proth witness for a whole batch

15 December 2026, Pacific time · Sixth research round

[The divisor proof](QUARTER.md) gives a short verification criterion. Here I use it to certify multiple primes with one integer, connect the result to arithmetic tensor geometry, and measure where the computation goes. The packed calculation is slower than independent tests in this experiment.

## 1. A shared witness with a single GCD

Use an even $n$ and a finite set of distinct positive coefficients $k\equiv1\bmod6$, $k<2^n$. Exclude the cube cases and choose a common $r$ meeting the [divisor bound](QUARTER.md#2-divisor-exclusion) for every entry. Put

$$
t_k=1+k2^n,\quad P=\prod_k t_k,\quad L=\operatorname{lcm}_k k,
\quad d=2^{r-1},\quad a=3^{L2^{n-r}}\bmod P.
$$

Then

$$
\boxed{\gcd(P,a^d+1)=\prod_{t_k\ \mathrm{prime}} t_k.}
$$

Any prime dividing the GCD divides an entry and has order condition $2^r\mid q-1$. By the bound it must equal that entry. A prime entry cannot divide another since it would divide the nonzero coefficient difference, which is smaller than the entry. Thus each such prime occurs once in $P$. Conversely, for a prime entry $3^{(t_k-1)/2}=-1\bmod t_k$, and $L/k$ is odd. Raising this identity to $L/k$ includes that entry in the GCD. The formula tolerates shared factors among composites.

**Important distinction.** An arbitrary input $a$ certifies every hit. It cannot certify the misses. The specific construction above also certifies the misses because every prime is guaranteed to be included.

In one 32-entry batch at $n=192$ a single 6,404-bit witness and $r=59$ certified exactly $k=133,211,721$. The example below reproduces the result from scratch. All inputs can be read directly from [the fixture generator](study_quarter.py). The [saved hexadecimal witnesses](results/shared_proth.csv) are in repetition zero of each group.

~~~python
from study_quarter import fixtures
from quarter_proth import shared_input, classify, joint_ratio, ceil_log2
n,r,ks = next(x for x in fixtures() if x[0]==192 and len(x[2])==32)
a = shared_input(n,ks,r)
assert classify(n,ks,r,a)[0] == (133,211,721)
assert ceil_log2(joint_ratio(n,ks,r,a)) == 3
~~~

## 2. The tensor functional counts certified entries

Let $D(z)$ be the width-one two-point diagonal with entries $1,z$. The normalized local direct-sum rule in [the arithmetic tensor geometry application](https://4unitmaths.com/erh-openai.pdf#page=28) gives the loss
$G(D(z))=\sum_q \log_2(2/(1+q^{-v_q(z)}))$ for positive integer $z$. Use $H=1+(a^d\bmod P)$ and take the difference

$$
J=G(D(P))+G(D(H))-G(D(PH)).
$$

At each prime let $u=q^{-v_q(P)},v=q^{-v_q(H)}$. Its factor in $2^J$ is

$$
\frac{2(1+uv)}{(1+u)(1+v)}.
$$

It is exactly one off the common support. On the support, $q$ equals a prime entry by the divisor bound, $u=1/q$ and $v\le1/q$. If there are $c$ certified entries, then

$$
c-\frac{2c}{2^n\ln 2}<J\le c\qquad(c>0).
$$

Indeed the shortfall per entry is at most $2\log_2(1+1/q)$. For $c=0$ we have $J=0$. In all batches here $2\#\{k\}<2^n\ln2$, so **$\lceil J\rceil$ counts exactly the primes certified by any witness**. The [implementation](quarter_proth.py) uses exact fractions and integer bit lengths. It computes the GCD and identifies its prime entries first, then obtains each required valuation of $H$ by division. No other factors of $P$ or $H$ are needed. This isolates an informative interaction of the arithmetic tensor losses. Evaluating it still uses the modular powering step.

## 3. Timed test of four ways to organize the work

The [GMP implementation](shared_proth.cpp) rotated order over four repetitions of 36 batches. The fixtures use $n=128,192,256,384,512,768,1024,2048$, $7\le k<1024$, removing cubes where required and factors through 1024. The surviving entries at each $n$ are pairwise coprime. The first 2, 4, 8, 16 or 32 are selected, truncating when $n$ times the batch count exceeds 16,384. Samples overlap. All four methods agreed on 384 memberships across 200 distinct candidates, yielding ten distinct primes. These are small arithmetic controls without a discovery claim.

* **Scalar** runs the ordinary base-3 Proth test independently and multiplies the positive entries.
* **LCM** constructs the common witness above and performs one GCD.
* **CRT** combines $3^k\bmod t_k$ into one seed by the Chinese remainder theorem before shared squaring and verification.
* **Prefix** shares $3^{2^{n-r}}\bmod P$ then finishes separately modulo each $t_k$.

The table shows median elapsed time divided by the scalar time, paired within each repetition. It includes setup and final decisions. Smaller is better.

| Entries | LCM | CRT | Prefix |
|---:|---:|---:|---:|
| 2 | 1.42 | 1.45 | 1.28 |
| 4 | 2.21 | 2.11 | 1.71 |
| 8 | 4.26 | 4.03 | 3.08 |
| 16 | 6.79 | 5.78 | 4.38 |
| 32 | 12.53 | 6.89 | 4.87 |

The product modulus grows with the number of entries. The full 127,195-entry record group would require over 2,017 GiB for one packed residue alone. No such product was constructed. The unfavorable timing also means the shared certificate gives no practical case for attempting that allocation.

## 4. A faster single-candidate CPU kernel

The [arithmetic implementation](proth_redc.cpp) uses [GMP low-level operations](https://gmplib.org/gmp-man-6.2.0.pdf#page=66) for a specialization of [Montgomery reduction on Proth moduli](https://opencryptology.org/2024/1890/versions/20241122T073207Z.pdf#page=4). It is independent of the tensor proof. Set $B=2^{64}$, $m=\lfloor n/64\rfloor\ge1$, $K=k2^{n\bmod64}<B$ and $t=1+KB^m$. The Montgomery scale is $R=B^{m+1}$. For $0\le X<t$, write $X^2=U B^m+V$ with $0\le V<B^m$. Compute

$$
S=U-KV,\quad D=S\bmod B,\quad X'=(S-Dt)/B.
$$

Since $t\equiv1\bmod B$, the division is exact. As $B^m S\equiv X^2\bmod t$, the result is $X^2/R\bmod t$. More precisely $X'=(X^2-(V+D B^m)t)/R$, with the multiplier of $t$ between 0 and $R-1$. Thus $-t<X'<t$ and one addition corrects a negative result. The code uses one limb multiply-subtract pass after squaring. For initial conversion it first multiplies by $B$ modulo $t$ and then by $B^m$ using a single-limb division by $K$.

A simpler control keeps ordinary residues. Split $X^2=U2^n+V$ and $U=kQ+S$. Then $V+S2^n-Q$ is the answer up to adding $t$ if negative. This uses single-limb division each step. Both methods beat generic modular exponentiation in the larger examples.

[Complete tests](results/proth_redc.csv) measured six rotating runs on twelve inputs, including the base power, conversions and final residue. All full residues matched. Selected medians on the local Apple M4 follow, in milliseconds.

| $n$ | $k$ | GMP powm | Simple reduction | Montgomery |
|---:|---:|---:|---:|---:|
| 512 | 223 | 0.056 | 0.095 | 0.031 |
| 4,096 | 43 | 8.979 | 3.900 | 2.945 |
| 8,226 | 6,291,457 | 51.742 | 20.927 | 17.647 |
| 16,418 | 6,291,457 | 283.324 | 117.290 | 104.085 |

[At record size](results/proth_scale.csv), $n=136279842,k=7$, the candidate is known composite by 1451. Three rotating trials used the same dense seeded operand and **only four squares**, including conversions. Median time was 10.208 s for generic GMP powering, 1.611 s for simple reduction and 1.600 s for Montgomery. The full residues agreed, also checked separately modulo 1451. The ratio of 6.38 against generic GMP shrinks to 1.007 against simple specialized reduction. This small difference may be noise. The measurement includes setup and gives no sustained throughput, GPU comparison or full primality result. Another 1,040 small boundary and random comparisons run inside the binary.

## Reproduce

Use Python 3.10+, C++17 and 64-bit GMP with C++ bindings and compiler support for 128-bit unsigned integers. The commands below write into build. The scale command uses a bounded CPU experiment on the known composite only.

~~~sh
python3 -m unittest -q
python3 study_quarter.py check
sh tools/build_cpu.sh
python3 study_quarter.py extra build
python3 study_quarter.py inputs | build/shared_proth > build/shared_proth.csv
build/proth_redc > build/proth_redc.csv
build/proth_redc --scale > build/proth_scale.csv
python3 study_quarter.py check build
~~~

The first check replays the archived certificates independently using Python powers on the individual inputs and also reports the measured timing ratios. The final check uses the regenerated files. [Tests](test_quarter.py) include a composite that would pass an unguarded test, explicit divisor enumeration, the cube exclusions, the two shared factors, the exact tensor count and checks against archived residues.
