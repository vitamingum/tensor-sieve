# What arithmetic tensor geometry can read before a witness closes

15 December 2026 · Working derivation and exact local checks

**The two-by-two score occurs again inside the trace multiplication tensor at every depth.** A pair of local measurements also gives a signed version of the score, recording which square root of 2 is reached at each prime divisor. For the family below I can extract that sign from local data, but I do not have an efficient way to obtain the data before the recurrence. This distinction matters to the search.

The connection to arithmetic tensor geometry here is the normalized local functional, including its direct-sum, tensor-product and integral-change rules. The Gauss sum in [the exponent experiment](EXPONENT.md) and the primality proof in [the Proth experiment](PROTH.md) can each be proved with classical arithmetic alone. I use the [ERH manuscript, §§4.2–4.3](https://4unitmaths.com/erh-openai.pdf#page=28) as a source of functional rules. No ERH or abc conclusion is needed.

## 1. Exact loss on the multiplication tensor

Let $N=2^p-1$ for an odd prime $p$, $f(X)=X^2-2$, $F_j=f^{\circ j}$ with $F_0=X$, $d=2^j$, and $j\ge1$. Let $T$ be multiplication in $A_j=\mathbb Z[X]/F_j$. Write $T_h$ for the tensor with its output multiplied by $h(X)$, where multiplication by $h$ is nonsingular over the rationals. Use width one, distinct placements, normalization one, and write $\Phi_q=2^{B_q}$ for the exponentiated local supremum. At odd $q$,

$$
\Phi_q(T_h)=\sum_{F_j(\xi)=0}q^{-v_q(h(\xi))},\qquad \Phi_q(T)=d.
$$

Indeed $F_j$ is separable modulo every odd prime. A critical root would have an iterate 0 before level $j$, impossible since $0\mapsto-2\mapsto2\mapsto2$. The [splitting proof](ROUND2.md#why-the-local-formula-survives-a-field-extension) applies with a separate valuation on each coordinate. Over a finite unramified splitting ring, split modulo $q^m$, absorb the unit parts and apply the direct-sum formula. The error from lifting matrices is bounded by a fixed dimension factor times $q^{-m}$. Cancel the auxiliary multiplication tensor by multiplicativity and take the limit. Equivalently these valuations are the Smith exponents of multiplication by $h$ at $q$, since invertible row and column operations over the unramified extension preserve them. This is why the small checks can use exact integer matrices.

## 2. Embedding the original score at every level

Set $b=2^{(p-1)/2}$, $H_\sigma=1-\sigma b F_{j-1}(X)$, $\sigma=\pm1$. In $A_j$,

$$
H_+ H_-=1-2b^2=-N.
$$

The determinant of either multiplier is $(-N)^{d/2}$. The geometric functional is unchanged by the invertible rational map. At primes outside $N$, including 2, the integral map is locally invertible. At $q\mid N$, write $Q=q^{v_q(N)}$. Exactly half the roots have $bF_{j-1}(\xi)=\sigma\bmod q$, and the other sign is a unit there. Each selected coordinate has valuation $v_q(N)$. Therefore

$$
\Phi_q(T_{H_\sigma})=\tfrac d2(1+1/Q),\quad
2^{G(T_{H_\sigma})-G(T)}
=\prod_{q\mid N}\frac{2Q}{Q+1}.
$$

Here $G$ denotes summed geometric minus local functional, as in [the first note](RESEARCH.md). This is exactly the initial matrix score in exponential form. The dependence on $j$ cancels. More generally, using only the top $s$ levels via $h=g(F_{j-s}(X))$ repeats each valuation on $2^{j-s}$ coordinates, so the local loss is exactly the one at depth $s$. Increasing the unused depth cannot increase that loss.

## 3. Detecting a branch in the joint loss

Let $a$ be an integer. For $1\le r\le j$, use the multiplier

$$
U_r=\prod_{i=0}^{r-1}(F_i(a)+F_i(X))
=\frac{F_r(a)-F_r(X)}{a-X}.
$$

The right-hand side is polynomial division. Its coefficients require at most $r-1$ steps of the forward sequence in the factored representation. For an odd prime $q$ let $v=v_q(F_j(a))$ and $m=2^r-1$. Then

$$
\Phi_q(T_{U_r})=d-m(1-q^{-v}).
$$

**Proof.** At any lifted root $\xi$ of $F_j$, $(a-\xi)U_j(\xi)=F_j(a)$. If $v=0$ there is no loss. Otherwise $a$ reduces to a simple root of $F_j$ and lifts uniquely to a root in its residue class. On that class the divided difference is a unit by the derivative. There are $2^r$ roots modulo $q$ with $F_r(\xi)=F_r(a)$, since this fiber is part of the separable $F_j$ fiber. On the other $2^r-1$ of these roots $a-\xi$ is a unit, $U_r$ vanishes modulo $q$, and all the later factors are units because each is $2F_i(a)$ modulo $q$ for $r\le i<j$. The valuation of $U_r$ is exactly $v$. Outside the fiber $U_r$ is a unit.

For $r<j$ and $q\mid N$, measure

$$
D_\sigma=\Phi_q(T_{H_\sigma})-\Phi_q(T_{H_\sigma U_r}).
$$

If $v=0$, both drops are zero. If $v>0$, let $s_q=b F_{j-1}(a)\bmod q\in\{+1,-1\}$. All $m$ affected roots lie in this one branch. With $L=m(1-q^{-v})$, the exact drops are $D_{s_q}=L/Q$ and $D_{-s_q}=L$. This gives a signed quantity

$$
\boxed{\frac{D_- - D_+}{D_-+D_+}=s_q\frac{Q-1}{Q+1}.}
$$

Its absolute value plus one is the original local ratio. Its sign identifies the root reached modulo $q$. Even $r=1$ uses only $a+X$ for the prefix. The formal signal exists that early. Evaluating the full functional still depends on the large algebra.

## 4. Exact tests and the cost of that signal

[The matrix implementation](tensor_loss.py) computes four local values using valuation-minimizing elimination on rational matrices. It compares the drops with independent modular recurrence predictions. The [16 comparisons](results/tensor_contrast.csv) all agreed, including zeroes. A separate [test](test_batch_loss.py) checks all 30 original scores through exponent 127 at depth two and a lifted input with $47^2\mid F_2(a)$.

Consider $N=2^{23}-1=47\cdot178481$ and $j=2,r=1$. The input $a=3$ hits only 47 because $F_2(3)=47$. For a controlled opposite-sign example I deliberately combined roots modulo the two known factors by the Chinese remainder theorem, obtaining $a=3411827$. Then $F_2(a)=0\bmod N$. The measured contrasts are $23/24$ at 47 and $-89240/89241$ at 178481. The branch GCDs recover the two factors directly

$$
\gcd(N,1-2048(a^2-2))=47,\qquad
\gcd(N,1+2048(a^2-2))=178481.
$$

This planted example is below the depth needed for primality. It tests information content and is not a factor discovery. At $p=127,a=-510,j=114$, the scalar recurrence gives $F_{113}(a)=2^{64}\bmod N$ and predicts the positive sign. A matrix of dimension $2^{114}$ was never built.

**Sensitivity bound.** For any multiplier of degree $m<d$ with at least one coefficient a unit at $q$, at most $m$ coordinates can vanish modulo $q$. The local loss is at most $\log_2(d/(d-m))$. For $U_r$, even maximal loss is bounded by $-\log_2(1-(2^r-1)/2^j)$. For $H_\sigma U_r$ the relative drop against the half-size baseline is at most $2(2^r-1)/2^j$. Thus the normalized sign can be large even when its numerator and denominator are differences between nearly equal large quantities. At $j=114,r=1$, each relative drop is at most $2^{-113}$.

This rules out extracting an early signal from coarse independent approximations to these four values. It leaves open an algorithm for the **joint difference** that avoids computing the separate values. Such an algorithm would have to work without the prime factors, and a fair comparison should include a direct modular power or GCD. [The Proth experiment](PROTH.md) gives one setting where exact local information at specified small primes really can be calculated for many candidates together.
