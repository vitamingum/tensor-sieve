# Removing columns before the Mersenne collision product

16 December 2026 · [Kernel](axis_stride.hpp) · [Matched timings](results/stride_times.csv) · [Audit](test_axis_stride.py)

The [previous grid](AXIS_COLLISION.md) puts a guaranteed collision in a matrix whenever the candidate is composite. We can force the relevant exponent to be a multiple of 12. This replaces the column sequence by a new geometric progression and lets us retune the rectangle. A second filter shifts different rows to share missing columns. At exponent 107 the median time fell from 3.492 s to 1.448 s. Both methods still take exponential work in the bit length.

The derivation uses elementary congruences and the previous product contraction. No historical priority or independent review is claimed.

## 1. An integral exponent with a denominator of 12

Let $p>3$ be prime, $N=2^p-1$, $m=2p$ and $T=(N-1)/m$. Any prime factor $q$ of $N$ has the form $1+mk$ since 2 has order $p$ modulo $q$. Its cofactor $r=N/q$ is also 1 modulo $m$. Write $r=1+m\ell$, so

$$
T=k+\ell+mk\ell.
$$

Choose $w=4$ if $p=1\bmod 3$, and $w=8$ otherwise. The useful restriction is

$$
\boxed{12\mid k(\ell+w).}
$$

* Every prime factor of $N$ is $1$ or $-1$ modulo 8. Indeed $2^{(q-1)/2}=1\bmod q$. Doubling the representatives $1,\ldots,(q-1)/2$ and reducing to signed representatives permutes their absolute values. Comparing products, the number of negative signs $(q-1)/2-\lfloor q/4\rfloor$ must be even. This gives the two claimed classes. The cofactor is in the same set, and $N=-1\bmod8$ forces opposite signs. One of $k,\ell$ is thus divisible by 4. So $4\mid k(\ell+w)$.
* Since $N=1\bmod3$, $q$ and $r$ are either both 1 or both $-1$ modulo 3. In the first case $3\mid k$. In the second $m\ell=-2\bmod3$ while $mw=2\bmod3$. In either case $3\mid k(\ell+w)$.

For $d=12$ we may use a row function

$$
G(x)=\frac{x}{d}\left(B\frac{T-x}{1+mx}-a\right),\qquad a=dA-wB.
$$

At an actual factor $G(k)$ is integral. Crucially, $dG(k)=k(B\ell-a)$ is a multiple of $k$. We do **not** require $G(k)$ itself to be a multiple of $k$. With a unit seed $b$, write $\alpha=b^m$ and $\beta=\alpha^d$ modulo $N$. Then $\beta^{G(k)}=1\bmod q$. We can therefore test a row $X=\beta^E$ against columns $Y_j=\beta^j$ with $j=E-G(k)$. The code also permits $d=1,3,4$ using just the applicable constraints on $w$.

For example, when $p=67$ and the wheel below has period 385, the following single cell gives a proper divisor from the curved part of the grid.

~~~python
from math import gcd
n = 2**67 - 1
alpha = pow(3, 134, n)
x = pow(alpha, 41093214262469172, n)
y = pow(alpha, 12 * 1326, n)
assert gcd(x-y, n) == 193707721
~~~

## 2. Choosing a rectangle and proving coverage

Let $H,V$ be positive integers satisfying $d m^3 H^3 V^2\ge N$. The width before the optional extra filter is $3V$. The program chooses $L=\lceil(N/(dm^3))^{1/5}\rceil$ by integer arithmetic. The balanced option takes $H=V=L$. For the wider grid take $H=\lceil L/2\rceil$ and the least sufficient $V$ if $H\ne L$. The implementation accepts a percentage for $H$ relative to $L$. The factor of 12 affects the fifth root, so it does not predict a twelvefold runtime improvement.

For $1\le k\le HV$, stop at $K=\lfloor(\lfloor\sqrt N\rfloor-1)/m\rfloor$ if smaller. Only four of twelve residues survive. Modulo four we need $k=0$ or $-p$, and modulo three we exclude $1+mk=0$. Within each class take batches $k=i+dj$ of length $3V$. Set $X=\alpha^{-i}$. Then $X=Y_j\bmod q$ for an actual factor.

Above $HV$, take the first unused index $s$, set $J=\lfloor s/H\rfloor$, $h=\min(s+J,K)$ and $c=1+mh$. Cover through $\min(s+2J,K)$. Choose the last continued fraction convergent $A/B$ to

$$
\lambda=\frac{N/c^2-1+mw}{md}
$$

with $B\le Q=\lfloor J/V\rfloor$. The exact change is

$$
G(h+u)-G(h)=(B\lambda-A)u-\frac{BNu^2}{dc^2(c+mu)}.
$$

For $|u|\le J$ within the block, the linear term has magnitude at most $J/(Q+1)<V$. Both $c$ and $c+mu$ exceed $mHJ$. The second term has magnitude less than $N/(dm^3H^3V)\le V$. Thus $-2V<G(k)-G(h)<V$. Set $E=\lceil G(h)\rceil+V-1$ and $0\le j=E-G(k)<3V$ at a factor. All candidate indices are covered.

We use the original [unit and exact-match checks](AXIS_COLLISION.md#3-why-accidental-collisions-do-not-break-the-proof). A repeated power modulo the whole input triggers a complete fallback to the original algorithm. The saved scan used that fallback at $p=11$. A proper gcd at spacing is already a factor. For a whole-input match on a curved row, use $v=d(E-j)$ in the quadratic check with $D=B+ma$ and $S=B(N+1)+ma-m^2v$. The equation $Dq^2-Sq+BN=0$ can now have negative leading coefficient or even become linear. Both signs and the linear case are handled. These checks are needed before taking the product of all unmatched rows.

## 3. Sharing missing columns

Choose a squarefree period $P$ coprime to $mdN$. The implementation supports divisors of $5005=5\cdot7\cdot11\cdot13$ for $p\ge17$. For each prime $t\mid P$, the condition $1+mk\ne0\bmod t$ excludes one possible $k$ residue. For each of the remaining $t-1$ residues the cofactor index is fixed,

$$
\ell=(T-k)(1+mk)^{-1}\bmod t.
$$

The image of $G(k)$ therefore misses at least one residue $z_t$. Precompute one missing value per pair $(a,B)\bmod t$. Choose $0\le\delta<P$ by the Chinese remainder theorem with $\delta=z_t-E\bmod t$ for all $t\mid P$. Replace the row by $\beta^{E+\delta}$. A genuine column moves from $j$ to $j+\delta$, which cannot be zero modulo any $t\mid P$. In small rows use $\delta=(1+mi)/(md)\bmod t$ and multiply the row by $\beta^\delta$. The new index is again coprime to $P$.

Extend the column span once to $3V+P-1$ and retain only indices coprime to $P$. This also explains how an exact match in a padded small row is handled. Subtract its shift and check the resulting index is within the original row. All column differences were checked over the extended span, so there is at most one possible match per row modulo each prime factor.

The filter is decided before constructing the product polynomial. It saves column lookup, output extraction and gcd work. The packed convolution and initial spacing check still see the full span. Counting the removed cells as saved multiplications would overstate the benefit.

## 4. Two limits of the congruence argument

**Universal stride.** Suppose a constant $u$ is to force $d\mid k(\ell+u)$ for all locally admissible residues, using only the factor equation, the modulo-eight signs and the requirement that both factors be units at the auxiliary primes. Then $d$ divides 12. This limit applies only to this row function and the specified local information.

* Modulo 8 in the index variables, use $k=4$. The other index is odd, so divisibility by 8 requires $u$ odd. Taking an odd $k=-p\bmod4$ instead forces $\ell$ divisible by four and $u$ even. Both choices give allowed signs since $1+mk$ is odd and invertible.
* Modulo 9 take two $k$ values separated by 3 in the nonzero class giving $1+mk=-1\bmod3$. They are units and their cofactor indices differ modulo 9. Indeed the difference between the two values of $(T-k)/(1+mk)$ is $-N$ times the input difference divided by the two denominators. A single $u$ cannot cancel both.
* At any prime $t\ge5$ coprime to $N$ there are at least two distinct nonzero $k$ with nonzero denominators, even when $t\mid m$. The same difference formula gives distinct cofactor indices. A prime dividing $N$ is excluded from this auxiliary-unit argument.

**Full-period filters.** Consider any squarefree $P\le W$ coprime to $mdN$ and a row of $W$ consecutive column indices. Suppose we keep all columns compatible with the factor equation modulo $P$, allowing translations. At each prime $t\mid P$ there are $t-1$ admissible input residues. Each output has at most two preimages since clearing $1+mk$ gives a quadratic. If the polynomial for a value is identically zero, this bound fails. For the curved rows here, identity would require $t\mid B$ and $t\mid a$, impossible since $a=dA-wB$, $t\nmid d$ and $\gcd(A,B)=1$. Thus there are at least $\varphi(P)/2^{\omega(P)}$ image residues per full period by the Chinese remainder theorem. The small rows alone require all $\varphi(P)$ residues per period, since their index map is affine with invertible slope.

Consequently at least $W/(2\cdot4^{\omega(P)})$ positions survive this local test. Since the product of $s$ distinct primes is at least $(s+1)!$, $\omega(P)=O(\log W/\log\log W)$. The count remains $W^{1-o(1)}$. This argument only considers full-period local tests. It does not bind a method using global relations, shorter-than-period sets or a product computed without explicit lists.

## 5. Measured results

Apple M4, one CPU thread, GMP, base 3. Each sample includes setup, the modular products and the verdict inside the executable. It excludes process startup, CSV output and the independent Python audit. The [paired runs](results/stride_times.csv) rotate the starting method by trial, with five samples at 89 and three at 107. Times are medians in milliseconds. The wheel uses period 385 at 89 and 5,005 at 107.

| Method | Time at 89 | Time at 107 | Rows at 107 | Retained columns at 107 |
|---|---:|---:|---:|---:|
| Previous grid | 180.69 | 3,492.15 | 506,407 | 331,830 |
| Stride 12 | 114.96 | 2,386.60 | 326,577 | 201,876 |
| Wider grid with stride 12 | 74.72 | 1,607.46 | 157,461 | 570,972 |
| Wider grid plus shared missing columns | 68.79 | 1,448.08 | 157,460 | 331,431 |

The last row is 2.63 times faster at 89 and 2.41 times faster at 107 than the first. At 107 the wheel removes about 42% of the wider grid's columns for about 10% less elapsed time. One padded full match is handled explicitly. As a separate reference, the [earlier folded Lucas–Lehmer run](results/primality_speed.csv) at 107 took 3.02 microseconds. The improved grid still takes about 479,000 times as long.

At exponent 127 the [previous grid](results/axis_127.csv) took 111.17 s, the [wider grid](results/stride_127.csv) took 45.30 s and the [wheel](results/stride_127_wheel.csv) took 40.45 s. These are individual timings from separate runs. The wheel retained 4,746,169 of 8,248,116 column positions and checked 12,425,983,028,252 implicit cells after handling one exact match. The input is a known prime.

The [wide-grid scan](results/stride_grid.csv) through 113 and the 127-bit run agree with Lucas–Lehmer at all 30 odd prime exponents through 127. The [tests](test_axis_stride.py) check 10,208 small combinations of exponent, base, stride and grid shape, another 432 wheel cases, 4,000 synthetic pairs, and individual cells for six actual factors. The results establish an implementation gain. The scaling in the bit length is still exponential.

## 6. Reproduction

Build with a C++17 compiler and 64-bit GMP with its C++ bindings. Run from the repository root.

~~~sh
sh tools/build_axis.sh
printf '67 3 12 50 385\n89 3 12 50 385\n' | build/axis_collision wheel
printf '107 3 12 50\n' | build/axis_collision stride
python3 stride_study.py
python3 -m unittest -q test_axis_collision test_axis_stride
~~~

Each input line contains the prime exponent, seed, stride and row density percentage. Wheel mode adds the period. The previous two-field mode is unchanged. The executable limits exponents to 127. To replace the timing records, run the study with the --run option. Adding --large also repeats the two 127-bit runs, which can consume several GiB. The default audit reads saved results without rewriting them.
