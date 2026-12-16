# A tensor certificate for primality and a way to evaluate it in blocks

Round 24 · 15 December 2026 · Apple M4

**Is this a tensor primality test?** Yes, in the sense that the existence of a small-description tensor whose entries are all invertible is equivalent to primality for the two families below. The tensor gives a way to organize and compress the calculation. Its arithmetic content can also be stated as one scalar product and a greatest common divisor. No result about the Riemann hypothesis or abc is assumed. I derived the construction from scratch without checking prior work. Historical novelty is unknown.

**Result.** Using seed 3, I obtained full primality certificates for the known examples $2^{89}-1$ and $2^{107}-1$. For the latter, two different ways of grouping 59,523,847,406,782 possible factor indices gave exactly the same product after removing the known scale. The faster run took 38.8 seconds. The work still grows exponentially with the bit length. This round provides no world record or speed advantage over practical primality tests.

## 1. The tensor in plain terms

Picture a set of tokens with $m$ positions around a circle. Make a copy of that circle for each successive power of a seed $b$. If the candidate has a small prime divisor, two tokens must occupy the same residue modulo that divisor. A tensor lists every way such a collision could occur. We only need to establish that its entries are all invertible modulo the candidate. Their product answers that question.

| Candidate $N$ | Conditions | Circle multiplier $\omega$ | Circle size $m$ |
|---|---|---:|---:|
| $2^p-1$ | $p$ odd prime | $-2$ | $2p$ |
| $x^D+1$ | $x$ even, $D\ge2$ a power of two | $x$ | $2D$ |

Modulo **every** prime $q$ dividing $N$, $\omega$ has order exactly $m$. In the first case $2$ has order $p$ since its order divides the prime $p$ and $2\ne1$ modulo $q$. Multiplication by $-1$ doubles that odd order. In the second case $x^D=-1$ modulo $q$, so the order divides $2D$ and cannot divide $D$. These are odd divisors. Multiplication by $\omega$ partitions the nonzero residues into circles of size $m$. Thus $q=1+mk$ for some integer $k$.

Put

$$
K=\left\lfloor\frac{\lfloor\sqrt N\rfloor-1}{m}\right\rfloor.
$$

Choose an integer $b$ coprime to $N$. Arrange $k=1,\ldots,K$ in rows of width $n$, completing the last short row separately. The three-index tensor for the full rows is

$$
\mathcal T_{tij}=1-\omega^t b^{1+i+nj},\quad 0\le t<m,\quad 0\le i<n,\quad 0\le j<\lfloor K/n\rfloor .
$$

It is a sum of two separable terms, the constant tensor and the product of the three lists $-\omega^t$, $b^{1+i}$ and $b^{nj}$. This low rank concerns the entries **before** multiplication. Multiplying all the entries is a nonlinear operation. We do not assume their inverses have low rank.

### Why a successful full check proves primality

For any $q\mid N$ prime, imagine the $m(K+1)$ tokens

$$
\omega^t b^j\pmod q,\qquad 0\le t<m,\quad 0\le j\le K .
$$

Within each circle they are distinct. A collision between two circles gives $1-\omega^t b^k=0$ modulo $q$ for a relative shift $t$ and a positive difference $k\le K$. This is exactly one of the forbidden entries, including the tail. Thus if the product of all entries is a unit modulo $N$, every prime divisor satisfies $q-1\ge m(K+1)>\lfloor\sqrt N\rfloor-1$. The integers force $q>\lfloor\sqrt N\rfloor$. A composite always has a smaller prime divisor than that threshold allows.

### Why a prime has a good seed

If $N$ is prime, for each $k$ the forbidden seeds obey $b^{mk}=1$ modulo $N$. A nonzero polynomial of degree $mk$ over a field has at most $mk$ roots. At most $mK(K+1)/2$ nonzero seeds fail in total. For $K\ge1$ this is at most $(mK)^2\le(\sqrt N-1)^2<N-1$. For $K=0$ every nonzero seed works. Therefore a successful seed exists exactly for primes. A fixed seed need not work. For example $b=2$ always has $b^{2p}=1$ for the Mersenne family, making any nonempty test inconclusive with that seed alone.

### A concrete cell

For $N=2047$, $m=22$, $K=2$, $b=3$, at shift 14 and difference 1,

$$
1-(-2)^{14}\cdot3\equiv2024\pmod{2047},\qquad \gcd(2024,2047)=23 .
$$

This is an explicit composite witness. For $N=8191$, $m=26$, $K=3$ the three collapsed factors are 5130, 2852 and 6348. Their product is invertible modulo 8191. This proves primality.

## 2. Removing the circle axis exactly

The $m$ powers of $\omega$ have pairwise invertible differences modulo $N$ since they are distinct modulo every prime divisor. Hence

$$
\prod_{t=0}^{m-1}(1-\omega^t Y)=1-Y^m\quad\text{over }(\mathbb Z/N\mathbb Z)[Y].
$$

For a proof, the monic polynomial $X^m-1$ vanishes at each $\omega^t$. Divide out its first monic linear factor. The remaining roots persist because their differences with the first are units. Repeat to get all factors, then reverse the coefficients. This works for composites, including repeated prime factors.

Set $z=b^m$ modulo $N$. The entire test now asks whether

$$
F_K(z)=\prod_{k=1}^{K}(1-z^k)
$$

is a unit. This is the scalar version. The code uses the tensor identity to eliminate the first axis without visiting it. On small inputs [the tests](test_fold_product.py) expand the literal tensor and compare it with the compressed result.

* A full unit result proves **prime**.
* A unit result up to a shorter limit $L$ proves only **screened** through $1+mL$.
* A proper divisor verified by exact division proves **composite**.
* A zero product modulo $N$ may mix several factors or come from a bad seed. The program inspects smaller pieces for a proper divisor. If none is recovered the result is **unresolved**.

For example, at $p=29$ the packed product is zero modulo $N$, while inspecting the smaller pieces finds the divisor 233. No zero product alone is reported as a proof of compositeness.

## 3. Combining a rectangle into one ordinary integer multiplication

A block contains $nr$ exponents $a+s(i+nj)$ for $0\le i<n$, $0\le j<r$. Put $\rho=z^a$, $u=z^s$, $w=u^n$ and

$$
P(T)=\prod_{i=0}^{n-1}(1-\rho u^i T).
$$

Row $j$ needs $P(w^j)$. For a straight run use $a=s=1$, $n=\lfloor\sqrt K\rfloor$, $r=\lfloor K/n\rfloor$. The tail contains fewer than $n$ terms.

### Coefficients without division

Write $B(i)=i(i-1)/2$, $S_i=\prod_{h=i+1}^n(1-u^h)$, $D=S_0$. The scaled coefficients are

$$
C_i=[T^i]D P(T)=(-\rho)^i u^{B(i)} S_i S_{n-i}.
$$

To derive them, cancel the common factors formally to get $(1-\rho T)P(uT)=(1-\rho u^n T)P(T)$. Comparing consecutive coefficients gives $(1-u^i)p_i=-\rho u^{i-1}(1-u^{n-i+1})p_{i-1}$. Multiply through as a formal polynomial identity before substituting any residues. Starting at $p_0=1$ gives the formula above. Thus two lists of products suffice, even when a putative denominator is a zero divisor.

### All row values at once

Use $B(i+j)=B(i)+B(j)+ij$ to build two arrays

$$
A_{n-i}=C_i w^{B(n)-B(i)},\qquad H_l=w^{B(l)},\quad 0\le l<n+r.
$$

The ordinary convolution coefficient at $n+j$ equals

$$
\sum_{i=0}^n A_{n-i}H_{i+j}=D\,w^{B(n)+B(j)}P(w^j)\pmod N.
$$

Take array entries in $[0,N-1]$. Pack them as digits of two integers in a power-of-two radix strictly above $(n+1)(N-1)^2$. One integer multiplication now supplies the row results in separate digit positions. The radix bound prevents even a single carry leaking between them. The program uses whole 64-bit words. Preparing the lists, extracting the rows, multiplying them and processing the tail all take additional work.

The block output equals the desired product times

$$
W=D^r w^{r B(n)+\binom r3}.
$$

A unit output guarantees a unit unscaled product regardless of whether the scale was invertible in advance. If the scale vanishes the code tries to extract an actual factor. In the straight run the extra $D$ factors are already among the tested terms. For general progressions the scale can cause additional inconclusive seeds. For independent checking, a successful result can be normalized by multiplying by $W^{-1}$ after the test. No inversion is needed to make the prime decision.

## 4. Checking fewer indices

Every missing index $k$ is safely covered by an included multiple $v$ since $1-z^k$ divides $1-z^v$. A straight interval can therefore be replaced by its upper half by doubling each index until it reaches that half.

For Mersenne inputs there is a further restriction. Write $q=1+2pk$ for a prime divisor. Since $2^p=1$ modulo $q$, $2^{(q-1)/2}=1$. Double the residues $1,\ldots,(q-1)/2$ and replace the larger results by their negative representatives. Their absolute values are a permutation of the original list. Comparing products shows $(q-1)/2-\lfloor q/4\rfloor$ must be even. Hence $q\equiv\pm1\pmod8$ and $k\equiv0$ or $-p\pmod4$.

If $q$ is an actual small factor index $k=(q-1)/(2p)$, multiplying all nonzero residues modulo $q$ by $b$ permutes them, so $z^k=b^{q-1}=1$ modulo $q$. It therefore suffices to retain

1. multiples of four in $(K/2,K]$, and
2. indices congruent to $-p$ modulo four in $(\lfloor K/4\rfloor,K]$.

Every multiple of four reaches the first set by doubling. Any allowed odd $k\le K/4$ reaches it by first taking $4k$. Larger allowed odd indices are kept as is. This leaves about $5K/16$ terms in two progressions. They preserve coverage of possible small divisors. They need not reproduce the straight product or fail on exactly the same seeds.

The lower-memory version breaks those progressions into rectangles. The two runs for exponent 107 use different rectangle sizes. Their raw products and scales differ.

## 5. What was measured

[The survey](results/fold_survey.csv) runs 37 inputs in each of two modes with seed 3. All 74 results agree with their small-case labels. The survey includes every odd prime exponent through 89, twelve even bases raised to the fourth power plus one, and two more powers of two plus one. The two larger reruns are separate. Times are local CPU observations, including preparation and extraction, excluding process startup and printing.

| Input | Full index bound $K$ | Packed products | Time | Result |
|---|---:|---:|---:|---|
| $2^{89}-1$, full rectangle | 139,770,270,201 | 1 | 0.833 s | Prime |
| $2^{89}-1$, reduced | 139,770,270,201 | 2 | 0.595 s | Prime |
| $2^{107}-1$, reduced | 59,523,847,406,782 | 25 | 38.801 s | Prime |
| $2^{107}-1$, different rectangles | 59,523,847,406,782 | 43 | 52.750 s | Prime |

The [25-block run](results/fold_107.csv) and [43-block run](results/fold_retile.csv) each retained 18,601,202,314,620 indices. Their normalized products agree modulo $2^{107}-1$ at

$$
160473229427119632799069458757040.
$$

This checks sensitivity to block boundaries within one implementation. The residue by itself is insufficient to verify a primality proof. A verifier must check the product calculation too.

[Three paired repeats per input](results/fold_benchmark.csv) compare a direct C++ loop and the single-rectangle method for the **same full product** using GMP. All 15 pairs satisfied the scale identity even on composites where dividing out the scale could be invalid.

| $p$ | Direct median | Packed median | Direct / packed |
|---:|---:|---:|---:|
| 31 | 0.0759 ms | 0.0375 ms | 2.0× |
| 47 | 9.37 ms | 0.286 ms | 32.8× |
| 53 | 52.57 ms | 0.783 ms | 67.1× |
| 59 | 468.14 ms | 2.363 ms | 198.1× |
| 61 | 891.39 ms | 3.809 ms | 234.0× |

The baseline is a direct evaluator of this formula. The ratios say nothing about a speedup over an optimized independent primality algorithm.

## 6. Can we fold again?

There is a precise obstruction to one natural recursion. Write $Q_j=P(w^j)$ for the unscaled, straight row products. Suppose the input is prime and the seed passes the full test with $K\ge n^2$. In the field modulo $N$, all coefficients $p_i$ of $P$ are nonzero by the coefficient formula. Also $1,w,\ldots,w^n$ are distinct since $w=z^n$ and $z^k\ne1$ for $1\le k\le n^2$.

The matrix of shifted values, extending the same formula to $0\le a,b\le n$, factors as

$$
[Q_{a+b}]_{a,b=0}^{n}=V\,\operatorname{diag}(p_0,\ldots,p_n)\,V^T,\qquad V_{ai}=(w^i)^a.
$$

The transpose of $V$ evaluates degree-at-most-$n$ polynomials at $n+1$ distinct points, so its kernel is zero. The shifted matrix has rank **$n+1$**. A formula for the whole row sequence as a sum of $R$ geometric terms would give rank at most $R$. In particular, for $n\ge2$ the sequence cannot have the same constant-minus-one-power form as the original input. This argument uses the extended sequence. It does not rule out shortcuts for a shorter prefix, a product-only identity or a different representation.

With unrestricted memory one rectangle uses $O(\sqrt K)$ modular operations plus a multiplication of integers with $O(\sqrt K(\log N+\log K))$ bits. Fixed-size blocks eventually increase the number of multiplications linearly with $K$. For a Mersenne input even the ideal single rectangle has side length about $2^{p/4}/\sqrt{2p}$. At the illustrative exponent 136,279,841, **the side length itself has about 10.26 million decimal digits**. This is the obstacle to taking the current construction to record scale.

The research target is an identity for the product of the $Q_j$ that avoids constructing their full sequence. The rank argument makes a specific prediction about which kind of identity cannot work.

## 7. Reproduce

The implementation is in [fold_product.cpp](fold_product.cpp), with a [study driver](fold_study.py) and [tests](test_fold_product.py). It uses a 64-bit build of C++17 with GMP and unsigned 128-bit arithmetic. On this project's Mac, run

```sh
sh tools/weights_compile.sh fold_product.cpp fold_product
build/fold_product dump minus 2 11 3 full
build/fold_product fold minus 2 89 3 full
build/fold_product reduced plus 8 4 3 full
python3 fold_study.py
python3 fold_study.py benchmark
python3 fold_study.py 107
python3 -m unittest -q test_fold_product
```

The 107 command reruns both large examples. The unit suite checks their saved records, expands small tensors literally, compares every row of small compressed results with direct arithmetic, tests the index coverage separately, and checks the shifted rank. Guards reject searches exceeding local resource limits. A shorter numeric bound in place of `full` produces only a screen when the bound falls below the proof threshold.
