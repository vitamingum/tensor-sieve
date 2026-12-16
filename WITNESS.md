# Constructing a Mersenne witness from a multiplication tensor

15 December 2026 · Third research note · Working derivations, no claim of priority

**Follow-up.** [Projecting from the top of the tower](RANK_TWO.md) removes the quadratic cost described here. It uses exactly the usual Lucas–Lehmer squaring count. That note also gives a lower bound for polynomial maps on arbitrary inputs.

**We can construct the witness from the exponent alone. The construction costs more than a Lucas–Lehmer prefix.** One algorithm combines an odd number of roots in a single determinant. Another follows one root through successive two-dimensional algebras. Neither constructor takes factors, a Lucas–Lehmer residue or a precomputed root as input.

For $N=2^{31}-1$, the determinant selected 33 of 64 roots and returned **472209806**. Here is the entire check, each arrow being a square minus two modulo $N$.

$$
472209806\to412118230\to1136397991\to334931089\to965946939\to65536\to0.
$$

For $N=2^{127}-1$ the two-coordinate algorithm produced **70570692573015013928358676484578175573**. Its 30-step check ends at zero. Both examples are double Mersenne primes, $M_{M_5}$ and $M_{M_7}$. The corresponding ordinary checkpoints are 1570086542 and 75767585679605360512739263520802144959.

| Construction | What it achieved | Cost observed |
|---|---|---|
| Determinant of a selector | Valid witnesses at all five Mersenne-prime exponents from 13 to 61 | 24.60 s at 61 bits, exponential space |
| Two-coordinate contraction | Valid witnesses on 11 primes, up to 1,279 bits | 5.69 s at 1,279 bits |
| Same branch by modular square roots | Same 11 witnesses as the two-coordinate algorithm | 1.31 s at 1,279 bits |
| Ordinary LL prefix | Reference for the same verification depth | 0.00275 s at 1,279 bits |

The determinant and branch algorithms can return different valid roots. The first uses an algebraic norm on a whole subset. The other two agree on the same individual branch. The timings are for construction alone on this Mac. No record-scale primality test was run.

## 1. The criterion and its dependency

Let $n\ge13$ be prime, $N=2^n-1$, $R=\mathbb Z/N\mathbb Z$, $f(x)=x^2-2$ and $F_j=f^{\circ j}$. Set

$$
s=\lfloor n/4\rfloor-1,\qquad d=2^s,\qquad m=(N-1)/2=2^{n-1}-1.
$$

We want $F_s(a)=0$ in $R$. The [previous proof](DOUBLE.md) uses [Niwa v2, Corollary 2](https://hexagonmath.org/pdf/2611.01272v2#page=1), a recent preprint whose formalization I have not independently audited. For each prime $q\mid N$, a trace root gives a root of $U^2-aU+1$ of order $4d$. Frobenius fixes or exchanges the two roots, so $q\equiv\pm1\pmod{4d}$. Niwa excludes every proper divisor in those classes. This is the only external divisor bound needed for the quarter-length primality inference. The algebraic construction of a zero is independent of that bound. The earlier note also proves a self-contained variant at approximately one third depth.

## 2. The odd projector

Start with the algebra $A=R[X]/F_s(X)$ and its multiplication tensor $T$. For $h\in A$, let $m_h$ denote contraction with $h$ on one input of $T$. It represents multiplication by $h$. The norm of $h$ is $\det m_h$. This determinant makes the following choice useful.

$$
H=1-X,\qquad \operatorname{Norm}_{A/R}(H)=F_s(1)=-1,\qquad E=H^m.
$$

The norm equality is the characteristic polynomial identity for multiplication by $X$. Since $m$ is odd, $\det m_E=-1$ for **every** candidate. No root or factor is needed for this identity.

If $N$ is prime, $F_s$ splits into $d$ distinct linear factors over $R$. Indeed the cyclic norm-one group over $\mathbb F_{N^2}$ has order $2^n$, and pairing elements of order $4d$ with their inverses gives $d$ traces. None equals 1. Euler's criterion applied componentwise now gives $E^2=1$.

Conversely, suppose the calculation gives $E^2=1$. Define

$$
P=(1-E)/2,\qquad P^2=P,\qquad \det(I-2m_P)=-1.
$$

In a splitting field this selects precisely the coordinates where $E=-1$. Its determinant forces an odd count. The next step turns that parity into a scalar witness and works over the candidate ring itself. In fact it works for **any** idempotent $P$ satisfying the displayed determinant condition.

### Converting an odd subset into one trace

Adjoin $i^2=-1$ to get $B=R[i]$, then use $C=B[Z]/(Z^d-i)$. Equivalently $C=R[Z]/(Z^{2d}+1)$ with $i=Z^d$. Put $X=Z+Z^{-1}$. Then $F_s(X)=Z^d+Z^{-d}=0$.

The map $A\otimes_R B\to C$ is an isomorphism. In the monic trace basis $1,V_1,\ldots,V_{d-1}$ with $V_j(X)=Z^j+Z^{-j}$ for $j\ge1$, each pair of columns $j,d-j$ has diagonal 1 and off-diagonal $-i$. The determinant is 2, a unit. The middle column has coefficient $1-i$, also a unit. Thus the determinant of multiplication by $E$ stays $-1$ over $B$.

Define a single element and take its relative norm.

$$
Y=1-P+ZP,\qquad c=\operatorname{Norm}_{C/B}(Y).
$$

Idempotence kills the mixed terms in every power. In particular,

$$
Y^{2d}=1-P+Z^{2d}P=1-2P=E,\qquad c^{2d}=-1.
$$

Conjugation sends $i\mapsto-i$, $Z\mapsto Z^{-1}$ and fixes $P$. Hence $Y\bar Y=1$ and $c\bar c=1$ by compatibility of determinant with conjugation. Write $c=u+iv$. The returned scalar is

$$
\boxed{a=c+\bar c=2u,\qquad F_s(a)=c^d+c^{-d}=0.}
$$

This algebra does not assume the answer. Norms here are determinants of maps on free modules, including when $N$ is composite. For the indicated exponent range the full sign test $E^2=1$ is therefore equivalent to primality, subject to the divisor bound. A failed sign identity unconditionally rules out a prime by the forward implication.

[The code](tensor_witness.py) never constructs a $d$ by $d$ matrix. At each norm step write $Y(Z)=U(Z^2)+ZV(Z^2)$. Multiplying by $Y(-Z)$ gives $U(t)^2-tV(t)^2$ for $t=Z^2$. After $s$ steps two coefficients remain. Squaring uses exact packed integer multiplication with enough guard bits for every coefficient. No floating-point threshold is used.

### What the arithmetic tensor functional sees

Take the integral lift of $g=H^{N-1}-1$ and twist the output of the integral multiplication tensor by $m_g$, giving $T_g$. Let $B_q$ denote the local supremum at normalization 1 with base-two logs, three distinct placements and width $w=1$, as in the [earlier functional calculation](ROUND2.md#why-the-local-formula-survives-a-field-extension). This uses the rules in [the arithmetic tensor geometry application, §§4.2–4.3](https://4unitmaths.com/erh-openai.pdf#page=28). The untwisted value is $B_q(T)=\log_2 d$ at every odd $q$ by separability of $F_s$.

* If $N$ is prime, every coefficient of $g$ is divisible by $N$. Factoring out $N$ and applying the remaining integral output map shows $B_N(T)-B_N(T_g)\ge\log_2 N$.
* If $N$ is composite, $g$ cannot vanish identically modulo **any** prime $q\mid N$. Otherwise the same norm construction over $\mathbb F_q$ produces a trace root there, contradicting the divisor bound. Multiplication by $g$ on $1,1$ therefore exposes a unit coefficient. Projecting to it gives $B_q(T_g)\ge0$, hence $B_q(T)-B_q(T_g)\le\log_2 d=s$.

The resulting local loss separates the two cases. Equivalently the GCD of $N$ and **all coefficients** of $g$ is either $N$ for primes or 1 for composites. The sign identity can be checked directly once the coefficients are known. Computing that tensor is the expensive part. The witness comes from the norm and parity argument. The functional alone does not select it, and the experiments do not rely on ERH or abc.

## 3. Keeping only two coordinates

To avoid storing $2d$ coefficients, follow one branch. Start at $t=0$ with $-1-t$ a nonsquare for prime $N\equiv3\bmod4$. At level $j$, extend by $X^2=b=2+t$. If $N$ is prime and $j\le s$, both children exist and are distinct by splitting of $F_j$. In this quadratic algebra

$$
\operatorname{Norm}(-1-X)=1-b=-1-t.
$$

Exactly one child $r$ has $-1-r$ a nonsquare. This preserves the invariant. Compute $(-1-X)^m=u+vX$ using the two-dimensional multiplication tensor. Since the two signs are opposite, $u=0$ and $bv^2=1$. The selected child is $r=-bv$, so $r^2=b$ and $f(r)=t$. Iterate for $s$ levels. This keeps only one path through the relative norms. It need not equal the oriented product of all the selected roots in §2.

An equivalent scalar implementation takes $r=b^{(N+1)/4}=b^{2^{n-2}}$ and chooses its sign using the Jacobi symbol of $-1-r$. This is the [usual finite-field square-root exponent for primes congruent to 3 modulo 4](https://people.clas.ufl.edu/jeremybooher/files/sqr_qnr.pdf). We explicitly check $r^2=b$. The first root is available by a shift, $2^{(n+1)/2}$. In later steps each exponentiation costs $n-2$ squarings. The resulting cost is $(s-1)(n-2)$ powering squarings plus checks and sign selection. The ordinary prefix takes $n-2-s$ squarings with subtraction.

| $n$ | $s$ | Ordinary prefix | Scalar powering squarings | Scalar / ordinary construction time |
|---:|---:|---:|---:|---:|
| 31 | 6 | 23 | 145 | 11.6× |
| 61 | 14 | 45 | 767 | 34.9× |
| 127 | 30 | 95 | 3,625 | 74.2× |
| 521 | 129 | 390 | 66,432 | 210× |
| 1,279 | 318 | 959 | 404,809 | 477× |

Ratios above 1 mean slower. The [Python timings](results/tensor_timings.csv) rotate method order and use the median of three construction runs with exact checks outside the timer. The small rows are sensitive to interpreter overhead. [All saved branch results](results/tensor_lifted.csv) agree with independent full LL outcomes on all 26 prime exponents from 13 through 127 plus the three larger prime controls 521, 607 and 1,279. The latter are selected successes.

## 4. Could shorter powers or tensor compression fix it?

**A lower bound for this particular selector.** Let $L$ be any positive integer with $H^{2L}=1$ in $A$. Apply relative norms down to level two. Since both $1-X$ and $-1-X$ have norm $-1-t$ at a quadratic step, every level-two root $t$ must satisfy $(1+t)^{2L}=1$. At depth exactly two, replace $t$ by $-t$ to get the same condition.

On each of the eight Mersenne primes from exponent 13 through 127, the least common multiple of the four orders of $(1+t)^2$ is **exactly $m=2^{n-1}-1$**. [The reproducible calculation](results/tensor_powers.csv) verifies the complete small factorizations of $m$, then removes a prime from the trial exponent only if all four modular powers still equal 1. It works without building the high-dimensional algebra. Thus these eight instances require $m\mid L$, even if the implementation never stores the tensor. This is an instance-specific result for powers of $H$.

In a multiplication-only chain starting from $H$, the largest formal exponent at most doubles per product. Here that forces at least $n-1$ products. The implementation uses $n-2$ general tensor squares plus the sparse maps that multiply by $H$. This bound does not cover different selectors, arbitrary additions or other arithmetic circuits.

For the scalar branch we also computed the order $k$ of each actual radicand $b$ on these paths. It is odd, and if $b^e$ is a square root, $2e\equiv1\bmod k$. The least positive exponent is $(k+1)/2$. At $n=127$, even optimally shortened separate multiplication chains starting from each $b$ require at least **3,576 products** in total, compared with 3,625 powering squares and 95 ordinary prefix steps. This bound excludes reuse across levels and assumes each root comes from powering its own radicand.

**Where low rank does occur.** For a known witness $a$ the real rank-one projector selecting its trace has coefficients in $R[Z]/(Z^{2d}+1)$ given by

$$
p_j=\frac{V_j(a)}{2d},\qquad
V_0=2,\quad V_1=a,\quad V_{j+2}=aV_{j+1}-V_j.
$$

Summing the two Fourier projectors for reciprocal roots proves this formula. Its coefficient array reshaped into rows of any fixed width has rank at most two by the recurrence. The reverse formula is $a=2p_1/p_0$. Thus a direct way to find the first two entries of this special projector would solve witness construction. Writing down its recurrence already assumes the unknown trace.

For the [actual sign projector](results/tensor_explicit.csv), arrange the $2d$ successive coefficients in rows of width $2^{\lfloor(s+1)/2\rfloor}$. At $n=13,17,19,31,61$ its ranks over $\mathbb F_N$ were **2, 4, 4, 8, 128**, the maximum possible in each case. The corresponding single-trace arrays all had rank two. At $n=61$ the selector chose 8,235 roots. These are exact ranks of this one reshaping, distinct from the rank of the multiplication operator or the full tensor. Other bases or selectors could behave differently.

## 5. As a compositeness screen

The first two levels give a necessary condition with $b=2+2^{(n+1)/2}$. Both square-root branches split for prime $N$, so

$$
b^{2^{n-1}}\equiv b\pmod N.
$$

This costs $n-1$ modular squarings. For all 559 prime exponents from 13 through 4,096, this test rejected 545 and left exactly the same 14 as a base-3 PRP and full LL. A partial pass gives no general primality conclusion. The [matched GMP comparison](results/tensor_screen.csv) used the same end-around carry reduction and rotated order over three passes. Median totals were **0.441 s** for the two-level test, **0.440 s** for base 3 and **0.447 s** for LL. Running this screen first offers no meaningful savings here.

## 6. The remaining research target

Look for an odd projector whose norm can be evaluated directly from a compact representation. It must break the symmetry between the two children somewhere. Any projector simply copied from the preceding algebra selects children in pairs and has even rank. The measured ranks and order bounds make two tempting choices unattractive, namely a direct low-rank representation of this Euler sign vector and a shorter power of the same $H$. A genuinely different selector or a way of calculating its norm without constructing its entries would be more useful. Even a free producer would leave the quarter-length verifier to accelerate.

### Reproduce

Run from the workspace root with Python 3.10+ and the standard library. Only the last comparison requires C++17 and GMP. The explicit run takes about half a minute here. The demo refuses exponential allocations above dimension 16,384 by default.

~~~sh
python3 tensor_witness.py 31 --method explicit
python3 tensor_witness.py 127 --method pair
python3 tensor_witness.py 127 --method scalar
python3 -m unittest -v
mkdir -p build
python3 witness_study.py explicit > build/tensor_explicit.csv
python3 witness_study.py lifted > build/tensor_lifted.csv
python3 witness_study.py powers > build/tensor_powers.csv
python3 witness_study.py timings > build/tensor_timings.csv
python3 witness_study.py two > build/tensor_two.csv
sh tools/build_cpu.sh
build/tower_screen > build/tensor_screen.csv
~~~

[Constructor](tensor_witness.py) · [Study](witness_study.py) · [Independent tests](test_tensor_witness.py) · [GMP comparison](tower_screen.cpp) · [Two-level scalar data](results/tensor_two.csv)

The tests independently enumerate oriented roots in a quadratic field for the explicit successes, compare the product with the computed trace, check small norm determinants over prime and composite rings, and verify every saved positive witness. The independent enumeration uses a known LL generator only as a test oracle.
