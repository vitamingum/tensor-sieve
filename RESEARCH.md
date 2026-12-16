# Arithmetic tensor geometry and Mersenne screening

Research note · 15 December 2026

The useful distinction is between a score that recognizes primes given local data and an operation that extracts a witness from the exponent alone. We can do the first for the actual cyclic convolution in a Mersenne square. For the second, changing the output matrix gives a cheap GCD experiment, with disappointing incremental yield.

The starting point is the five-page note supplied by Charles Burns, especially pp. 2–3 and 5. The extensions below are working derivations. No claim of priority or independent peer review is intended. The tensor arguments use the functional rules of [OpenAI's ERH manuscript, §§2.5 and 4.2–4.3](https://4unitmaths.com/erh-openai.pdf#page=28). The arithmetic tests and factor certificates require neither ERH nor abc.

## 1. What the exact ratio reveals

Write $N=2^p-1$ for an odd prime $p$, $Q_q=q^{v_q(N)}$ for the full power of a prime divisor, and $r=\omega(N)$. Use base-two logarithms. The original two-by-two matrix is equivalent to $\operatorname{diag}(1,N)$ over the integers. Its score satisfies

$$
R=2^D=\prod_{q\mid N}\frac{2Q_q}{Q_q+1}
=\frac{2^r N}{\prod_{q\mid N}(Q_q+1)}.
$$

The denominator on the right is the sum of the unitary divisors of $N$, obtained by independently choosing each full prime power or 1. In particular, for $r=2$ the **exact rational value** of $R$ recovers both prime powers. If $N=AB$ with $A,B$ those two powers, then

$$
A+B=4N/R-N-1.
$$

Solve the quadratic with that sum and product $N$. An approximation to $D$ need not give this information. This reduction does not prove a general factoring lower bound.

There are no proper powers here. An even power cannot be $7\bmod 8$. For odd $k>1$ and odd $b>1$, $(b^k+1)/(b+1)$ would be an odd divisor greater than one of $2^p$. Consequently $R<2$ exactly for a prime. A prime contributes one factor strictly below 2 and any two factors give at least $(3/2)^2>2$.

**A more useful target for approximation.** Every $q\mid N$ has order $\operatorname{ord}_q(2)=p$, so $q\ge 2p+1$. The composite case satisfies

$$
D\ge 2-2\log_2(1+1/(2p+1)).
$$

At $p=150{,}000{,}001$ the right side exceeds 1.99999999. A certified additive error of 0.49 bit, with the decision boundary at 1.5, would suffice at this scale. An exact ratio is unnecessary. The remaining challenge is to obtain any such bound from $p$ before doing equivalent arithmetic work. Floating-point evaluation at a threshold of exactly 1 is unsafe. Even the $p=127$ prime ratio rounds to 2 in binary64.

## 2. An exact three-index identity for cyclic squaring

The bit convolution in the supplied note is a genuine multiplication tensor. Let $Se_j=e_{j+1\bmod p}$ and define, with indices modulo $p$,

$$
C=\sum_{i,j}e_i\otimes e_j\otimes e_{i+j},\qquad
T=(I\otimes I\otimes(2I-S))C.
$$

For distinct placements with width $w>0$ (half the triangle perimeter), let $H$ be the geometric functional and $B_q$ the supremum of the admissible local functionals at normalization $\lambda=1$ over $\mathbb Q$. Write $G(U)=\sum_q(H(U)-B_q(U))$. The quantity here is **the change in loss**,

$$
\boxed{\displaystyle
\Delta=G(T)-G(C)=
\sum_{q\mid N}w\log_2\frac{p}{p-1+Q_q^{-1/w}} .}
$$

This avoids needing the loss of the untwisted convolution at the prime $p$.

**Proof.** The output map is rationally invertible, so $H(T)=H(C)$. Its determinant is $N$. Away from the divisors of $N$, the map and its inverse are integral at $q$, hence $B_q(T)=B_q(C)$, including at $q=p$.

For $q\mid N$, 2 is a primitive $p$th root modulo $q$. The derivative of $z^p-1$ at 2 is a unit modulo $q$. Lift the root to $\zeta$ modulo $q^m$ for any $m>v_q(N)$. Each lift can be obtained by correcting one base-$q$ digit via the derivative. The differences of distinct powers of $\zeta$ are units. Fourier transformation at $\zeta$ therefore has an inverse over this ring. It sends circular convolution to coordinatewise multiplication. Equivalently, apply inverse Fourier maps to the inputs and the Fourier map to the output, transposing on dual legs as needed. The two tensors become diagonals modulo $q^m$, with coefficients 1 for $C$ and $2-\zeta^j$ for $T$. Only $j=1$ has positive valuation, exactly $v_q(N)$ by the product of the coefficients.

To justify using modular diagonalization for functionals over $\mathbb Q$, lift the three matrices to integer matrices with determinants prime to $q$. They preserve each admissible $P_q$. Write the transformed tensor as $D_m+q^m W_m$ with $D_m$ an integral representative of the diagonal and $W_m$ integral. For $F(U)=2^{P_q(U)/w}$, folding a direct sum gives the triangle inequality (manuscript (4.2)). Thus

$$
|F(D_m+q^m W_m)-F(D_m)|\le q^{-m/w}F(W_m)\le q^{-m/w}p^3.
$$

The last bound follows by separating at most $p^3$ integral entries, each of value at most one under $F$. It holds uniformly for every admissible functional. The direct sum gives $F(D_m)=p$ or $p-1+Q_q^{-1/w}$ respectively. Sending $m$ to infinity proves the identity, including the supremum.

**Threshold.** Put $w=1$, for example by using three vertices of an equilateral triangle of side $2/3$. A single factor gives $2^\Delta<p/(p-1)$. Two or more give at least $[p/(p-1+1/3)]^2>p/(p-1)$, since $p\ge3$. Therefore

$$
N\text{ prime}\ \Longleftrightarrow\
2^\Delta=\prod_{q\mid N}\frac{pQ_q}{(p-1)Q_q+1}<\frac{p}{p-1}.
$$

For $p=11$ the ratio is $2047/1701>11/10$. For $p=13$ it is $8191/7561<13/12$. Both this threshold and the original matrix threshold passed all 30 exact checks in [the data](results/scores.csv).

**Why this does not yet screen.** Over $\mathbb Z/N\mathbb Z$ itself, 2 already supplies the Fourier root, since every prime divisor sees order $p$. Each $2^i-2^j$ for distinct indices is a unit. In that basis $2I-S$ has a single zero and $p-1$ units regardless of primality. Every prime factor loses the *same* Fourier coordinate. Computing this rank pattern once cannot count the distinct primes.

There is also a scale issue. AM–GM applied to $p-1$ ones and $Q_q^{-1/w}$ bounds each loss by $(\log_2 Q_q)/p$. Summing gives $\Delta\le(\log_2 N)/p<1$ at every placement. For a unit equilateral triangle ($w=3/2$), using $r<p/\log_2(2p+1)$ gives an even smaller bound

$$
\Delta<\frac{wp}{\log_2(2p+1)}\log_2\frac p{p-1}<0.077\ \text{bit}
$$

at the benchmark exponent. These bounds concern the difference, not the total loss of $T$.

## 3. Changing the output to find a proper divisor

For an integer polynomial $f$, replace the output matrix with $f(S)$. The same Fourier coordinates are now $f(2^j)$ modulo $N$. A necessary and sufficient condition for a prime $q\mid N$ to divide $\det f(S)$ is a zero at one of these coordinates modulo $q$. Compute

$$
g=\gcd\left(N,\det f(S)\right),\qquad
\det f(S)=\prod_{z^p=1} f(z).
$$

A proper GCD supplies a checkable divisor. A GCD of 1 or $N$ gives no verdict from this product. If different factors saturate different coordinates, separate products can sometimes recover a proper divisor. No full tensor needs to be built.

* For $f(z)=a-z$, the determinant is $a^p-1$. With $a=3^{2\,\mathrm{lcm}(1,\ldots,B_1)}$ this is exactly the [Mersenne P−1 stage 1 construction](https://github.com/gwoltman/gpuowl/blob/1f58cbc624bc8659f01ee556398bf164f32a500d/docs/pm1.md). The tensor interpretation alone saves no work.
* For $f(z)=z^2-z-1$, write $\alpha,\beta$ for the two roots. The determinant is $(\alpha^p-1)(\beta^p-1)=-L_p$ for odd $p$, where $L_0=2$, $L_1=1$, and $L_{j+2}=L_{j+1}+L_j$. This Lucas number is different from the Lucas–Lehmer iteration. [The GMP implementation](lucas_screen.cpp) uses fast doubling and one GCD. No factors are supplied.

For the benchmark exponent the quadratic probe misses the factor $q=18{,}900{,}000{,}127$. The linear choice $a=3^{126}$ hits it since $q-1=126p$. Indeed $2^{119848006}\equiv 3^{126}\pmod q$. This is a retrospective explanation using a known factor. Trial factoring found it first.

A related experiment uses the Kronecker difference of diagonal matrices with entries $x^{(30k)^d}$ and $x^{j^d}$, with $x$ the P−1 stage 1 residue, $j\in\{1,7,11,13\}$ and even $d$. Its determinant is the product of all pairwise differences. A zero tests whether the residual order divides $(30k)^d-j^d$. Degree 2 covers both $30k-j$ and $30k+j$. Higher powers are a [Brent–Suyama extension](https://members.loria.fr/PZimmermann/papers/ecm-submitted.pdf#page=10). This is an existing factoring technique. We used it as a control against crediting ordinary order collisions to new tensor machinery.

## 4. A bound for arbitrary changes on all legs

This extends the supplied copied-index argument. Suppose $d\ge2$, $n\ge2$, and every $A_j$ is a nonsingular $n$ by $n$ integer matrix. Put

$$
U=\sum_{i=1}^n A_1 e_i\otimes\cdots\otimes A_d e_i,\qquad
V=\prod_j|\det A_j|.
$$

All legs may be transformed. With distinct placements of width $w>0$ and $\lambda=1$,

$$
G(U)\le\frac{\log_2 V}{n}
\le\log_2\|U\|_2-\tfrac12\log_2 n .
$$

**Local proof.** Geometrically $H(U)=w\log_2 n$ by inversion over $\mathbb Q$. Use unimodular row operations to make the first matrix upper triangular, the second lower triangular, and all remaining matrices upper triangular. The opposing directions matter. In $k=mn$ copies retain only output words in which every symbol occurs $m$ times on each leg. At each position the first output symbol is at most the hidden input symbol, which is at most the second output symbol. The sums of the two output words agree. Equality holds position by position, fixing the hidden word. Every other leg must agree by the same sum argument. The projection is a diagonal of length $k!/(m!)^n$ times a scalar of absolute value $V^m$. Local monotonicity and tensor additivity now give

$$
kP_q(U)\ge w\log_2 \frac{k!}{(m!)^n}-m v_q(V)\log_2 q .
$$

Divide by $k$, let $m$ tend to infinity and sum the bounds on the losses.

**Norm proof.** Repeat the opposing triangularizations over the reals using orthogonal row transformations (QR, with reversed order for the lower triangle). These preserve the Euclidean norm. The all-equal output coordinate $i$ contains exactly the product of the $i$th diagonal entries. The product of the absolute values of these $n$ coordinates is $V$. Their squared sum is at least $n V^{2/n}$ by AM–GM. This proves the second inequality.

The global norm comparison has slack of at least half a log dimension for this whole family. That rules out obtaining a contradiction simply by redistributing a fixed determinant among local losses within this family. It does not rule out other tensors, stronger local constraints, or an efficient approximation to a score. The Fourier argument in §2 is separate because its diagonalization uses roots of unity.
