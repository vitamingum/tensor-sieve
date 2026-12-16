# A single Mersenne coordinate from a grid of collisions

16 December 2026 · [C++ kernel](axis_collision.cpp) · [Timings](results/axis_collision.csv) · [127-bit run](results/axis_127.csv) · [Audit](test_axis_collision.py)

The [reverse sieve](REVERSE_TENSOR.md) leaves a bit at each prime. Here we want only the bit at $N=2^p-1$ for an odd prime $p$. We obtain the same decision by encoding necessary consequences of a small prime divisor, then contracting their product. No input factors, Lucas residue or probable-prime test enter this kernel.

The main saving comes from turning a curved strip of possible factors into a row of a **rank-at-most-two matrix**. A product tree and one convolution check the whole matrix for a collision modulo any prime factor. The work is on the scale of $(N/(2p)^3)^{1/5}$ up to logarithms. This remains exponential in $p$. Section 6 gives a lower bound within this particular construction.

The construction combines geometry, multiplicative order and polynomial arithmetic. The argument is self-contained. No priority, external validation or new record is claimed. It uses no proposed theorem about RH or abc.

## 1. The one bit

The parity of unordered coprime positive factor pairs of $n>1$ is the parity of $2^{\omega(n)-1}$, where $\omega$ counts distinct prime factors. Indeed, each complete prime-power component must go on one of two sides. Equivalently, if $B(n)$ counts positive pairs $a<b$ modulo two, the bit is

$$
C(n)=\bigoplus_{\substack{d^2\mid n\\d\text{ squarefree}}}B(n/d^2).
$$

A given pair is included once for every squarefree divisor of its gcd. This multiplicity is odd exactly at gcd one. Mersenne numbers in our domain cannot be proper powers. Squares are excluded modulo four and $u^s+1$ for odd $s>1$, $u>1$ odd, has an odd factor greater than one after division by $u+1$. Thus $C(N)$ is the primality bit. Evaluating that divisor sum directly would still require locating divisors.

Instead, set $m=2p$ and $T=(N-1)/m$. For every prime $q\mid N$ the order of 2 modulo $q$ is $p$, so $q\equiv1\bmod m$. The same congruence holds for any product of those primes, including $N$ and $N/q$. For a possible small prime factor write

$$
q=1+mk,\qquad N/q=1+m\ell,\qquad T=k+\ell+mk\ell.
$$

The small-factor index $k$ lies between 1 and $K=\lfloor(\lfloor\sqrt N\rfloor-1)/m\rfloor$. If $K=0$ the bit is one.

Choose a unit $a$ modulo $N$, checking its gcd first, and put $\beta=a^m\bmod N$. Then $\beta^k=1\bmod q$ by Fermat's identity. **Any integer multiple of the unknown $k$ is a usable collision exponent.** The only unknowns in this last statement are used to prove coverage.

## 2. One short row for many unknown indices

For integers $A$ and $B>0$, define the rational function

$$
F(x)=x\left(B\frac{T-x}{1+mx}-A\right).
$$

At a true factor, $F(k)=k(B\ell-A)$ is an integer multiple of $k$. We choose $A,B$ separately for each interval to make $F$ nearly flat. All the rows will use the same columns.

Let $L$ be the smallest positive integer with $m^3 L^5\ge N$, and $W=3L$. The columns are $Y_j=\beta^j$, $0\le j<W$.

* For $1\le k\le\min(K,L^2)$ take blocks starting at $i=1,1+W,\ldots$ with row value $X_i=\beta^{-i}$. The column $j=k-i$ collides with that row modulo $q$.
* For the remaining indices start at $s=L^2+1$ and set $J=\lfloor s/L\rfloor$, $h=\min(s+J,K)$, $c=1+mh$. Cover $s$ through $\min(s+2J,K)$ and advance to $s+2J+1$. Even a clipped interval has $|k-h|\le J$.

For a large block take the last continued fraction convergent $A/B$ to

$$
\lambda(h)=\frac{N/c^2-1}{m}
$$

with $B\le Q=\lfloor J/L\rfloor$. Then $|B\lambda(h)-A|\le1/(Q+1)$. Indeed the scaled error is zero at an exact convergent. Otherwise, writing the rational using the next complete quotient and the two last convergents, the cross determinant is a unit in absolute value. The scaled error is therefore at most the reciprocal of the next denominator, which is at least $Q+1$.

The exact change at $u=k-h$ is

$$
F(h+u)-F(h)=(B\lambda(h)-A)u-\frac{BN u^2}{c^2(c+mu)}.
$$

The linear term has magnitude below $L$. Since $c,c+mu\ge1+ms>mLJ$ and $B\le J/L$, the subtracted term is smaller than $N/(m^3L^4)\le L$. Consequently

$$
-2L<F(k)-F(h)<L.
$$

Set $E=\lceil F(h)\rceil+L-1$ and $X=\beta^E\bmod N$. For a true factor, $j=E-F(k)$ is an integer between zero and $3L-1$. Therefore

$$
\boxed{X-Y_j\equiv0\bmod q.}
$$

The implementation computes the same ceiling with $R=(N+1)\bmod m^2$ and the identity

$$
\lceil F(h)\rceil=B\frac{N+1-R}{m^2}-Ah-
\left\lfloor\frac{B(c^2+N-cR)}{m^2c}\right\rfloor.
$$

The independent Python audit evaluates $F$ as a fraction. All geometric comparisons and roots use exact integers.

### A concrete cell

For $p=67$, $m=134$, $a=3$, the grid has 1,805 rows and 1,719 columns. One block starts at $s=1{,}443{,}581$, with $J=2{,}519$, $h=1{,}446{,}100$, $A=88$ and $B=3$. The resulting row exponent is $24{,}655{,}928{,}558{,}628{,}991$. At column 571 the gcd is 193,707,721. This is a divisor well beyond the initial small-index cutoff. The following computes the individual witness after the fact.

~~~python
from math import gcd
n = 2**67 - 1
beta = pow(3, 134, n)
assert gcd(pow(beta, 24655928558628991, n) - pow(beta, 571, n), n) == 193707721
~~~

## 3. Why accidental collisions do not break the proof

Before processing rows, check that all $\beta^j-1$ for $1\le j<W$ are units. Their product and one gcd suffice for a pass. On failure, a proper gcd gives a factor. An actual repetition modulo $N$ calls for a different generator, covered below. Once the check passes, every two columns differ by a unit, even modulo each unknown prime divisor of $N$.

A row may equal a column **modulo the whole candidate**, even when $N$ is prime. Look up exact matches before contracting. If $X=Y_j$, no other column of that row can collide modulo any divisor. Check the sole remaining possibility directly.

* For a small row try $q=1+m(i+j)$ in range.
* For a large row put $v=E-j$. A genuine index solves $(B+mA)k^2-(BT-A-mv)k+v=0$. Equivalently $q=1+mk$ satisfies $(B+mA)q^2-Sq+BN=0$ with $S=B(N+1)+mA-m^2v$. The kernel tests the discriminant, both roots, integrality, size and divisibility.

If these checks give no proper factor, discard the matched row. Example $p=13,a=45$ has two exact matches and is prime. Treating a zero product alone as compositeness would fail.

For every remaining row $X_i$ and column $Y_j$ form the conceptual matrix $D_{ij}=Y_j-X_i$ over $\mathbb Z/N$. If $N$ is prime every entry is now a unit. If $N$ is composite its smallest prime divisor forces a nonunit somewhere, unless we already found a factor. Hence the gcd of the product with $N$ decides the bit. A proper gcd is a factor. If it equals $N$, inspect the column gcds. If a column itself has gcd $N$, scan its individual cells until a proper divisor appears. All full equalities were already removed.

### Short-order bases

When the column list repeats modulo $N$ before $W$, its first repetition of 1 gives the exact order $d<W$. The tiny cases $p<23$ can finish by direct division. Otherwise try successive prime bases. Keep a unit of order the least common multiple of the orders seen. For two orders, assign each prime power in their lcm to an input containing it. Raise each unit to its original order divided by its assigned part. Their new orders are coprime, so the product has the desired lcm order. It remains an $m$th power. Repeat the column-spacing check when an order reaches $W$.

In the implemented range $23\le p\le127$, the first $p$ primes suffice even if no long order appears. Write $r$ for the last such prime, $b$ for its bit length and $s=\lfloor(p-1)/b\rfloor$. All products of $s$ distinct primes on the list are distinct positive integers below $N$. If the lcm stays at $d<W$, they all satisfy $x^{md}=1\bmod N$. For prime $N$ there are at most $md$ such roots. The code checks the strict inequality $\binom ps>md$ before returning a count-based composite verdict. The tests check $\binom ps>mW$ throughout that range. None of the saved base-3 runs needed this fallback.

For the asymptotic variant one may instead take $p^3$ primes below $p^4$ for sufficiently large $p$. There are enough because each prime's power in the central binomial coefficient $\binom{2t}t$ is at most $2t$ by the factorial valuation formula, while $\binom{2t}t\ge4^t/(2t+1)$. Take $t=\lfloor p^4/2\rfloor$. For $s=\lfloor(p-1)/\lceil4\log_2 p\rceil\rfloor$, the count $\binom{p^3}s\ge(p^3/s)^s$ is at least $2^{p/2-o(p)}$, enough to exceed $mW$ eventually. The extra number of trials is polynomial in $p$.

## 4. Contracting every cell

The matrix $D$ is a sum of two outer products. This is a statement about its entries. Computing their product needs extra structure. The row axis goes into a monic polynomial

$$
P(Z)=\prod_i(Z-X_i)=\sum_{i=0}^{r}P_iZ^i.
$$

For $t(d)=d(d-1)/2$ the identity $ij=t(i+j)-t(i)-t(j)$ gives

$$
\beta^{t(j)}P(\beta^j)=
\sum_{i=0}^r P_i\beta^{-t(i)}\beta^{t(i+j)}.
$$

Reverse the first list of coefficients. One convolution with the list of $\beta^{t(d)}$ returns every scaled column product. The scales are units. Each polynomial product packs nonnegative coefficients below $N$ into slots of at least $2p+\operatorname{bitlength}(\min(u,v))$ bits for operand lengths $u,v$. No coefficient carries into the next slot. The final gcd is unchanged by the scales.

There are $O(L)$ small rows and $O(L\log N)$ large rows because each step grows proportionally to $s/L$. Including power tables, tree construction, convolution and extraction, work and storage are $\widetilde O(L)$ with quasi-linear integer multiplication. Here the tilde suppresses factors polynomial in $\log N$. Space for the multiplication scratch arrays matters. The 127-bit experiment can use multiple GiB.

## 5. Results and baselines

One Apple M4 CPU thread, C++17 and GMP. The timer covers input checks through verdict and any factor isolation. It excludes process startup, CSV output and independent verification. Samples use base 3. The counts below include only rows retained for polynomial contraction.

| $p$ | Rows | Columns | Implicit cells | Result | Time | Samples |
|---:|---:|---:|---:|---|---:|---:|
| 61 | 776 | 792 | 614,592 | Prime | 1.83 ms | 5 |
| 67 | 1,805 | 1,719 | 3,102,795 | Factor 193,707,721 | 6.47 ms | 5 |
| 89 | 40,104 | 30,564 | 1,225,738,656 | Prime | 187.55 ms | 5 |
| 101 | 217,543 | 149,526 | 32,528,334,618 | Factor 7,432,339,208,719 | 1.382 s | 1 |
| 107 | 506,407 | 331,830 | 168,041,034,810 | Prime | 3.512 s | 3 |
| 127 | 8,444,982 | 4,790,523 | 40,455,880,505,586 | Prime | 111.17 s | 1 |

Times with multiple samples are medians. All 30 odd prime exponents through 127 agreed with a separate Lucas–Lehmer computation. Every reported factor divides its target. These are known inputs. The implicit cells count possible comparisons, not separate primality tests.

At exponent 107 the [earlier product test](results/primality_speed.csv) took 38.682 s and folded Lucas–Lehmer took 3.02 microseconds. The new method was about 11 times faster than the former and about 1.16 million times slower than the latter. Those baselines came from earlier runs on this machine. At exponent 89 the [strip sweep](results/reverse_mersenne.csv) took 3.618 s. It enumerates every smaller divisor, a stronger output than one decision.

At the illustrative exponent 136,279,841 the value of $L$ alone has about 8.2 million decimal digits. Even a single list of length $L$ would require about $10^{8{,}204{,}859}$ slots. No attempt was made at that scale.

## 6. Where this route stops

**Claim for interval covers.** Suppose $r$ real intervals cover all $x$ with $\sqrt N/2\le1+mx\le\sqrt N$. On each interval allow arbitrary integers $A$ and $B\ge1$, chosen separately. Require that the range of $F(x)=x(B(T-x)/(1+mx)-A)$ on that interval has length at most $w$. Then for $m=2p$, as $p$ increases,

$$
r+w=\Omega\left((N/m^3)^{1/5}\right).
$$

This restricts the size of explicit lists based on a continuous strip bound. It leaves open algorithms that exploit only some integer positions, use different functions or evaluate the final product without forming the lists. In particular, it is no lower bound on primality testing. The bound concerns the worst-case cover, before any factor is found.

**Proof.** Put $S=\sqrt N/m$. Clip the intervals to the stated band of length $S/2$. Those shorter than $t=S/(4r)$ can cover at most $S/4$ in total. The remaining intervals cover length at least $S/4$. The function $\lambda(x)=(N/(1+mx)^2-1)/m$ is decreasing, and

$$
F'=B\lambda-A,\qquad
\frac{2}{mS}\le-\lambda'(x)=\frac{2N}{(1+mx)^3}\le\frac{16}{mS}.
$$

On a remaining interval of length $d\ge t$, the midpoint of $F$ stands at least $Bd^2/(4mS)$ above the average of its endpoint values. This follows by subtracting a quadratic of second derivative $-2B/(mS)$ and applying concavity. Thus $B\le 4mSw/d^2\le D=4mSw/t^2$. At some point the absolute derivative is at most $w/d$ by the mean value theorem. Across the interval its change is at most $16Bd/(mS)\le64w/d$. Hence every slope value $y=\lambda(x)$ on that interval satisfies

$$
|By-A|\le\delta=65w/t.
$$

The images of the remaining intervals cover length at least $1/(2m)$ in $[0,3/m]$, by the lower derivative bound and monotonicity. If $\delta\le1$, there are at most $3B/m+3$ possible integers $A$ for each $B$. Each covers slope length at most $2\delta/B$. Consequently

$$
\frac1{2m}\le6\delta\left(\frac{D}{m}+1+\log D\right).
$$

Here $D\ge1$ since there is a long interval. Substitution gives an absolute constant $c_0>0$ such that

$$
c_0\le
\frac{m^3 w^2r^3}{N}
+\frac{m^2wr(1+\log D)}{\sqrt N}.
$$

If $r+w$ already exceeds $(N/m^3)^{1/5}$ the claim follows. Otherwise $\log D=O(\log N)$ and the second term tends to zero because $m=O(\log N)$. The first term forces the claimed lower bound. If $\delta>1$, then $wr>S/260$, giving an even stronger bound for sufficiently large $N$. This proves the claim.

**A specific opening.** The geometric argument bounds $F$ on every real point in each interval. At a possible factor we actually know $T-k$ is divisible by $1+mk$, or equivalently $T=k+\ell+mk\ell$ for an integer $\ell$. To improve the exponent within a related construction, try certifying a sparse set of permitted column indices using congruences *before* building the polynomial. A useful test would be a provable bound on the number of distinct required columns together with a way to construct them more cheaply than scanning the original grid. Simply checking the divisibility condition for each $k$ would reintroduce trial division.

## 7. Reproduction

From the repository root use Python 3.10+ and a C++17 compiler with 64-bit GMP, including gmpxx and the limb access functions. The full CPU build also builds this executable. The standalone build has no Accelerate dependency.

~~~sh
sh tools/build_axis.sh
build/axis_collision check
printf '67 3\n89 3\n107 3\n' | build/axis_collision
python3 axis_study.py
python3 -m unittest -q test_axis_collision
~~~

The native check compares 5,920 column products to direct cell multiplication, tests order combination and forces a case with two different prime factors in a single column. The Python tests examine every possible index through exponent 43, test the bounds on synthetic factor pairs, confirm two concrete collision cells, and run 2,000 small cases with varied bases when the binary is present. The saved run audit uses independent trial divisions of reported factors and Lucas–Lehmer for each decision. No independent formal proof checking is claimed.

To regenerate measurements through 113, use the following. The second command additionally reruns the larger 127-bit case. Both commands replace the respective CSV results.

~~~sh
python3 axis_study.py --run
python3 axis_study.py --run --large
~~~
