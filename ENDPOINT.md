# Testing a zero endpoint with a single carry

15 December 2026 · Apple M4 · [Two-step check](endpoint.hpp) · [Three-step check](cut_fourth.hpp) · [Independent tests](test_endpoint.py)

**We can sometimes decide the outcome without computing the last intermediate value.** For the original candidate, a short calculation rejects a nonzero endpoint from two steps away. It took 0.591 ms at the median on 18 full-width sample inputs. The square used by our previous shortcut took 30.022 ms. This is a 50.8× ratio for **one operation**. Those samples were random states at the candidate's width. We do not have the corresponding state on the actual record trajectory.

The number $9\cdot 2^{136279843}-1$ is still unclassified. A successful rejection saves at most one large square against the [previous decision rule](PROJECTION_LIMIT.md#1-one-exact-step-and-which-step-it-is). It still needs the first 136,279,839 iterations. At about 30 ms per iteration the projected full time remains about 48 days. There is no evidence here of a record prime or a tenfold gain in an entire test.

## The idea in plain language

When we multiply long numbers, each column sends a carry to its neighbor. For this special modulus the last carry wraps around to the first column. If the final answer is zero, that carry must be an integer small enough to fit in a known range. A few sums of digit products reveal its low bits. If those bits cannot belong to any integer in range, zero is impossible. A small result asks for an ordinary exact check. For example, starting two steps from the end at zero passes the filter but lands on 2.

This is a projection of the integral multiplication tensor onto a single scalar. It uses the [weighted basis](WEIGHTED.md) and the [prime-length experiment](RUNGS.md). The motivation is to retain just the local information needed for a contradiction. The arguments use elementary modular arithmetic and do not depend on any conjecture. They are working derivations with no claim of priority, peer review or formal verification.

## 1. When a failure settles primality

Write $F_0(x)=x$, $F_{j+1}(x)=F_j(x)^2-2$, $N=k2^n-1$, $r=n-2$. For the [admissible family](GENERATOR.md#why-exactly-the-primes-survive) the seed $w=V_k(9)$ satisfies
$$
 N\text{ prime}\iff F_r(w)=0\pmod N.
$$
For a composite in this family the terminal value is even coprime to $N$. Indeed any prime divisor also dividing that value would have to be $\pm1\bmod 2^n$ and the size bound excludes a proper divisor. The carry check uses only the necessary endpoint congruence.

* One step from the end, at $x=F_{r-1}(w)$, test $x^2=2\bmod N$.
* For $k=9$ and odd $n$, set $A=3\cdot 2^{(n+1)/2}$. Then $A^2=2(N+1)$. Two steps from the end, a prime must satisfy $x^2=2+A$ or $2-A\bmod N$. Either equality implies a zero endpoint, including over composite rings. For the fixed family with $n=30t+13$ and $n\ge127$, the two targets both reduce to 2 modulo $2^{64}$. The same gate tests both at once.
* Three steps from the end the necessary alternatives are $F_2(x)=A$ or $-A\bmod N$. Section 4 evaluates one scalar for these two alternatives.

A failure on an arbitrary input says something about that input alone. For a primality decision the prefix must start at the certified seed and be computed correctly.

## 2. Two sums for ordinary digits

Take $B=2^{32}$, $n=32m+e$, $c=k2^e$, $N=cB^m-1$. Assume $m\ge1$ and $0\le x<N$. Use $x=\sum_{i=0}^m d_i B^i$, with $0\le d_i<B$ below the top and $0\le d_m<c$. Split the raw square by the **sum of the input positions**, before carries,
$$
 x^2=L+B^m H,\qquad
 H=\sum_{i+j\ge m} d_i d_j B^{i+j-m}.
$$
The raw $L$ can exceed $B^m$. For target $y$, consider the rational scalar
$$
 T=\frac{c(L-y)+H}{N}=\frac{c(x^2-y)}{N}-H .
$$
Since $\gcd(c,N)=1$, $T$ is integral exactly when $x^2=y\bmod N$. For $|y|\le N$ an easy bound is $|T|\le (m+2)B+2c+4$. In fact $L<m(B-1)B^m$ by summing the low diagonals, and $0\le H<c^2B^m$ by positivity. Substitution gives the claimed bound.

Because $N$ is odd, $T$ always has a reduction modulo $B^2$, even when nonintegral. Only two anti-diagonals matter,
$$
 H\equiv\sum_{i+j=m}d_i d_j+B\sum_{i+j=m+1}d_i d_j\pmod{B^2}.
$$
For $m\ge2$ we have $N^{-1}=-1\bmod B^2$, so $T\equiv c(y-x^2)-H\bmod B^2$. The [Python model](endpoint_study.py) also handles $m=1$ by using the actual inverse. Compute the distance from this residue to the nearest multiple of $B^2$. **Reject** if that distance exceeds the bound. This is linear in the digit count and can be split into independent sums. The C++ implementation uses the two identical halves of each diagonal, correcting its middle term.

## 3. Directly on the transform digits

Converting between layouts just to perform the check would hide a cost. The [native check](endpoint.hpp) operates on the signed digit array already present after the preceding transform, with
$$
 D=2^\ell,\quad M=N+1=9\cdot2^n,\quad B_i=2^{\lceil in/D\rceil}3^{\lceil 2i/D\rceil},\quad
 X=\sum d_iB_i\equiv x\bmod N.
$$
For $H=\sum_{i+j\ge D}d_i d_j B_iB_j/M$, which is integral by the tensor identity, define
$$
 T=(X^2-y)/N-H=\left(\sum_i c_iB_i-y\right)/N,\qquad
 c_i=\sum_{a+b\equiv i\bmod D}\frac{B_a B_b}{B_{a+b}}d_a d_b.
$$
Take $16\le b=\lfloor n/D\rfloor\le23$ and $n$ odd. Every radix is at least $2^b$. Since the tensor weights are at most 6, Cauchy–Schwarz and the two tripled radices give $|c_i|\le 6\sum d_j^2\le6(D+16)2^{2b}$. Telescoping $B_{i+1}-B_i$ shows $(2^b-1)\sum B_i\le N$. Thus the bound used is
$$
 |T|\le \left\lfloor 6(D+16)2^{2b}/(2^b-1)\right\rfloor+2.
$$

At $D=2^{23}$ the bound is 3,298,591,507,298. Because $2^{64}\mid M$, $T\equiv 2-X^2-H\bmod 2^{64}$ for either of the signed targets. Only the first four digits contribute to $X$ and only four wrapped diagonals $i+j=D,\ldots,D+3$ contribute to $H$. This explains the difference from the ordinary two-diagonal layout.

For implementation details let $h=D/2$ and $u_i=\lceil in/D\rceil$. For $1\le i\le h$, $0\le j\le3$, $j<i$, the factor at $(i,D+j-i)$ is $6\cdot 2^{u_i-u_{i-j}}$ except at $(h,h)$ where it is 2. This uses odd $n$ so $(i-j)n/D$ is nonintegral. Doubling the half sum therefore requires subtracting $10d_h^2$ and adding the missing pairs $(h+1,h+1),(h+1,h+2),(h+2,h+1)$. The code uses unsigned word wraparound for all reductions.

## 4. Three steps away with a transposed transform

Here $x$ must satisfy $F_2(x)=\pm A\bmod N$ for a prime. Let $c_i$ denote the raw coefficients after applying $F_2$ in the weighted cyclic tensor, and let $T_0=\sum B_i c_i/N$. Then $T_\pm=T_0\mp A/N$ must be integral for one sign. Take either of the [two certified primes](results/weight_pair_fields.csv) at this width. In its field, $\rho^D=M$, $\omega$ is primitive of order $D$, and $p\nmid N$. With $Y_j=\sum_i d_i B_i\rho^{-i}\omega^{ij}$, a geometric sum gives
$$
 \boxed{T_0=\frac1D\sum_{j=0}^{D-1}\frac{F_2(Y_j)}{\rho\omega^{-j}-1}.}
$$
Indeed the inverse transform would multiply $F_2(Y_j)$ by $\sum_i(\rho\omega^{-j})^i=N/(\rho\omega^{-j}-1)$ in this contraction. No denominator can vanish. The [code](cut_fourth.hpp) transforms the reversed weights once and takes a dot product in transform order. The underlying principle of moving a linear operation onto the weights is standard. See [Bostan, Lecerf and Schost on transposed polynomial operations](https://cs.uwaterloo.ca/~eschost/publications/p33-bostan.pdf).

For the range check use the positive real $\theta=M^{1/D}$ and $a_i=d_iB_i/\theta^i$, with $L=\sum|a_i|$, $E=\sum|a_i|^2$. The cyclic square has maximum magnitude at most $E$ and absolute sum at most $L^2$. Its square therefore has maximum at most $EL^2$. Using $\sum \theta^i=N/(\theta-1)$ gives
$$
 |T_\pm|\le E(L^2+4)/(2^b-1)+|2\mp A|/N .
$$
The code rounds the resulting upper bound up conservatively. It bounds the factors $2^u3^v$ in each positive weight using linear chords on either side of $1/2$ and upper midpoint values 1.415 and 1.733. Convexity proves the bound. It rounds up to units of $1/32$ with integer arithmetic. Combining just two scalars by CRT gives the test modulo the product of the primes. If the bound is too wide the check simply cannot reject.

If inconclusive, the first field still contains the forward transform. The fallback squares it, finishes the inverse and carries, then uses the two-step gate. Only if needed does it finish with another square and exact comparison. This is deterministic throughout. The three-step version has no demonstrated advantage over an ordinary square followed by the new two-step gate.

## 5. Experiments

* [768 genuine prime-length trajectories](results/cut_rungs.csv) from [round 13](RUNGS.md) were checked one step from the end. All 744 composites were rejected. All 24 primes passed to the exact check. This reuses an existing cohort. There is no estimate of a probability of rejection on new candidates.
* [Seven complete smaller tests](results/cut_full.csv) used the two-step check. The two composites were rejected and the five primes confirmed. At $n=83413$ the last comparison went from 70.8 µs to 2.1 µs, while the full timed loops took 3.021 s and 3.040 s. At the prime $n=83415$ the filter added work. These timings are single runs from the seed with setup excluded. The $n=23647$ example uses ordinary digits because its native slots are too narrow for the four-diagonal formula.
* [Eighteen dense full-width samples](results/cut_bench.csv) at $n=136279843$ all failed the two-step condition and both layouts rejected them. The medians were 0.591 ms with native digits, 0.618 ms with ordinary digits, and 30.022 ms for the full square with subtraction in our parallel exact transform. These are operation times on the Apple M4 with each input already in its own layout. The test order rotated, with separate GMP checks. The native comparison excludes common table setup and the expensive preceding chain. No measurement is a production GPU comparison.
* [Stress controls](results/cut_stress.csv) exercised 40 inputs at each of two widths, including extreme digits. At each width both gates let 14 nonroots through. The controls also checked a shifted target equal to the actual integer result. No valid equality was rejected. These examples demonstrate why a pass alone cannot prove primality.
* [The three-step method](results/cut_fourth.csv) screened out 8 of 12 large random inputs. Reusing the forward calculation and applying the next gate resolved the remaining four. The median including fallback was 35.063 ms versus 59.693 ms for two preconfigured transforms. The extra preparation cost 162.856 ms, giving 197.919 ms for a single use. The calculation also agreed on all seven real smaller trajectories. At $n=343$ and $5893$ a separate, uncompressed integer tensor verified the projected distances directly.

## 6. Why one scalar still grows too large from the actual seed

The [previous limitation](FUSION.md#3-three-limits-on-delayed-carries) concerned reconstructing every coefficient. A single contraction could avoid it through cancellation. Here is a separate obstruction for **this particular carry and this actual starting number**, with no assumption about whether the candidate is prime. The scope is the absolute-size interval test on a single unnormalized block. It does not cover other invariants or intermediate reductions.

At $n=136279843$, $D=2^{23}$, the centered seed has only two nonzero digits. Its expansion is
$$
 345946302=-83778+880(3\cdot2^{17}).
$$
Write $a=83778$, $b=880(3\cdot2^{17})/\theta$, $R=a+b$ and $\omega=e^{2\pi i/D}$. Then $2^{16}<\theta<2^{17}$, $2600<b<5300$. The transform values over the complex numbers are $X_j=-a+b\omega^j$. For $s$ steps without carries and a zero target the analogous scalar is
$$
 T_s=\frac1D\sum_{j=0}^{D-1}\frac{F_s(X_j)}{\theta\omega^{-j}-1}.
$$
**Claim.** For $s\ge56$, $|T_s|>2^{16\cdot2^s-42}$. The implication is about the *size of the quotient*, even if it proves to be integral. A symmetric interval around zero containing this value covers every residue of any practical small auxiliary modulus. Thus the tested interval strategy cannot reject directly from this seed at full depth.

**Proof.** For $X=v+v^{-1}$ choose $|v|\ge1$. Then $F_s(X)=v^m+v^{-m}$ with $m=2^s$. The mode $j=D/2$ has $X=-R$ and $|v|=u=(R+\sqrt{R^2-4})/2>2^{16}$. Both terms of its trace are positive. We need a gap in $|v|$, which is stronger than a comparison of $|X|$ alone.

Set $\epsilon=2^{-51}$ and $R'=(1-\epsilon)R$. For another mode with angle $t=2\pi j/D$ and $X=x+iy$, we have $1+\cos t\ge8/D^2$ using $\sin(\pi/D)\ge2/D$. Since $y^2\le2b^2(1+\cos t)$ and $R'>a$,
$$
 x^2+\frac{R'^2 y^2}{R'^2-4}
 \le R^2-2ab(1+\cos t)+\frac{8b^2(1+\cos t)}{R'^2-4}
 \le R^2-ab(1+\cos t)< R'^2 .
$$
The last step uses $8a\cdot2600/D^2>2\epsilon(a+5300)^2$. These are [small integer checks](endpoint_study.py). This is the interior of the ellipse traced by $v+v^{-1}$ at $|v|=(R'+\sqrt{R'^2-4})/2$. Indeed the semiaxes for modulus $u'$ are $u'+1/u'$ and $u'-1/u'$. Consequently every other $|v|$ is at most $(1-\epsilon)u$, since $(1+\sqrt{1-4/R^2})/2$ increases with $R$.

For $s\ge56$, $(1-\epsilon)^m\le e^{-32}<2^{-40}$. Each other numerator has magnitude at most $2u^m2^{-40}$. Accounting for the denominator ratio $(\theta+1)/(\theta-1)<2$, the combined other terms have magnitude less than half the dominant term. Hence
$$
 |T_s|>\frac{u^m}{2D(\theta+1)}>2^{16m-42}.
$$

The calculation suggests a sharper research target. A useful early detector would need a congruence that survives repeated normalization, or a different projection with a provably bounded value. A large number of bits in this particular quotient is no general lower bound on primality testing.

## Reproduction

On macOS with Command Line Tools, Homebrew GMP and Python 3, run from the project root.

~~~sh
sh tools/build_cpu.sh
python3 -c 'from endpoint_study import report; report()'
python3 -m unittest -q
~~~

To rerun the experiments in a copy, use `sh tools/endpoint_trials.sh`. It verifies auxiliary fields before the native kernels and rewrites round 14 measurements. A CSV pass flag means the filter was inconclusive. The exact references determine the prime and hit columns. This was local research only, with no paid hardware, assignments or external submissions.
