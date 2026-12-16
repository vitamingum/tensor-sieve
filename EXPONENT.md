# Can the exponent choose a shorter trace?

15 December 2026, Pacific time · Fifth research note · Local computation on Apple M4

**The exponent supplies a valid shortcut with a small guarantee.** For a double Mersenne candidate with prime exponent $p=2^k-1$ and $k\ge5$, the trace $-4p-2$ must reach zero within $p-4$ steps if the candidate is prime. This saves two recurrence steps against a $p-2$ step Lucas–Lehmer run. The guarantee is sharp at $p=31$. The saving at $p=127$ is eleven steps. On the larger mixed sample the elapsed time increased slightly. There is no record discovery or large speedup here.

These are working derivations and local checks. I make no priority claim. [Background on Lucas–Lehmer and other starting values](https://cs.uwaterloo.ca/journals/JIS/VOL28/Roettger/roettger15.pdf#page=3) and [Conrad's proof of Lucas–Lehmer](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/lucas-lehmer-test.pdf) give context. The decision rule below is self-contained. It does not rely on the conjecture manuscripts or the recent divisor bound.

## 1. Using a different tensor input

Write $M_p=2^p-1=N$, $p\ge13$ a proven prime. Put $f(x)=x^2-2$, $F_j=f^{\circ j}$, with $F_0(x)=x$. The [previous round](RANK_TWO.md) reduced the rank-two projector boundary to a single trace equation $F_j(a)=0\pmod N$. Its polynomial lower bound concerned arbitrary top-level seeds. Here the seed depends on the exponent.

Let $\chi$ be the quadratic character modulo $p$ extended by zero at zero. Apply the cyclic convolution tensor $T_{ijr}=[i+j=r\bmod p]$ to $\chi,\chi,(2^r)_r$ over $\mathbb Z/N$. Because $2^p=1$ the value is $G^2$, where

$$
G=\sum_{i=0}^{p-1}\chi(i)2^i,\qquad
G^2=P:=(-1)^{(p-1)/2}p\pmod N.
$$

This specializes the [classical quadratic Gauss sum](https://kconrad.math.uconn.edu/blurbs/gradnumthy/Gauss-Jacobi-sums.pdf#page=3). For a direct ring proof, replace $i$ by $tj$ for each nonzero $j$ in the square. The inner sum over $j\ne0$ of $2^{(t+1)j}$ is $p-1$ when $t=-1$ and $-1$ otherwise, by permutation of the exponents. Summing against $\chi(t)$ gives $p\chi(-1)$. This uses neither division in the candidate ring nor primality of $N$.

Set a bit at each nonzero quadratic residue modulo $p$ to form $B$. Then $G=1+2B\bmod N$. [GMP measurements](results/gauss_scale.csv) include a population count and an independent full modular square in each case.

| Exponent | Mask construction | Square and check | $G^2$ as a signed integer modulo $N$ |
|---:|---:|---:|---:|
| 136,279,841 | 124.9 ms | 405.2 ms | 136,279,841 |
| 150,000,001 | 149.9 ms | 349.3 ms | 150,000,001 |
| 150,005,299 | 176.3 ms | 349.2 ms | −150,005,299 |

The second row is a known composite with divisor 18,900,000,127. These timings cover the identity only. No record-sized primality test was run. No external assignments were taken or results submitted.

## 2. A seed and a safe decision rule

For $1\le h<N$ set

$$
u=Ph^2,\qquad a_h=4u-2=f(2hG)\pmod N,\qquad J=\left(\frac{u-1}{N}\right).
$$

The large mask cancels from the seed. For small $h$, reciprocity computes $J$ using only small integers and modular powering. The supplementary symbols of $-1$ and $2$ are $-1,+1$ respectively since $N\equiv7\pmod8$. A zero symbol supplies a GCD. Check that it is a proper divisor. A positive symbol calls for another method. For instance $p=17,h=1$ has $J=+1$ and $N$ is prime.

Suppose $N$ is prime and $J=-1$. The discriminant $a_h^2-4=16u(u-1)$ is nonsquare because $u=(hG)^2\ne0$. The roots $z,z^{-1}$ of $X^2-a_h X+1$ are exchanged by Frobenius, so $z^{N+1}=1$. For any such trace $a$ with distinct roots,

$$
(a+2)^{(N-1)/2}
=\frac{(1+z)^{N-1}}{z^{(N-1)/2}}
=z^{-(N+1)/2}.
$$

Here $a_h+2=4u$ is square. Thus $z$ has order $2^d$ for $2\le d\le p-1$. Since $F_j(a_h)=z^{2^j}+z^{-2^j}$, its unique zero occurs at $j=d-2\le p-3$. After zero the sequence goes to $-2$, then $2$ forever. **Scan inclusively from index zero. Checking only for zero at the last index would falsely reject some primes.**

For the converse, if $F_j(a)=0$ then for every prime $q\mid N$ the corresponding root in $\mathbb F_{q^2}$ has order $2^{j+2}$, dividing $q-1$ or $q+1$. For $j+2>p/2$ we have $q\ge 2^{j+2}-1>\sqrt N$ for the stated range. This forces primality. [The reference implementation](exponent_seed.py) uses this elementary check.

* With $J=-1$ no zero through the proved deadline certifies compositeness.
* A zero satisfying the order bound certifies primality. A shorter hit triggers an ordinary LL fallback in the timed test. A short hit is never a reason to reject a candidate.
* With $J\ne-1$ and no proper factor the program uses LL. In particular the seed alone cannot screen all exponents.

## 3. Why the double family saves a second step

Let $k\ge5$ and $p=M_k$ be prime. Then $k$ is an odd prime, $P=-p$, $u-1=-2^k$ at $h=1$, and $J=-1$. Set

$$
\ell=(p+k)/2,\qquad b=2^{\ell+1},\qquad
a_1=2-2^{k+2}=-f(b)\pmod N.
$$

Write $S(i,j)=(M_i\mid M_j)$ for the Jacobi symbol. Reducing $i$ modulo $j$ preserves the symbol. For $1<i<j$, both Mersenne numbers are 3 modulo 4, hence $S(i,j)=-S(j\bmod i,i)$. Also $S(1,j)=1$.

Fermat gives $p=2^k-1\equiv1\bmod k$. Thus $S(k,p)=-1$. Since $\ell-k>k$ and $\ell\equiv(k+1)/2\bmod k$, reciprocity gives

$$
S(\ell,p)=-S(\ell-k,\ell)=S(k,\ell-k)
=-S((k+1)/2,k)=-1.
$$

In the last step the inner symbol is $-S((k-1)/2,(k+1)/2)=S(1,(k-1)/2)=1$. Consequently

$$
(b-2\mid N)=S(\ell,p)=-1,\qquad
(b+2\mid N)=S(2\ell,p)S(\ell,p)=+1.
$$

If $N$ is prime, the trace $b$ therefore hits zero by index $p-3$. Neither $b$ nor $f(b)=-a_1$ vanishes initially by size and invertibility. Passing to $-f(b)$ moves the first hit forward one step, since $f$ is even. This proves **$j\le p-4$**. The smaller case $k=3$ has the opposite sign pair.

[Checked double cases](results/gauss_double.csv) use the earlier definition $s=\lfloor p/4\rfloor-1$. Given the observed hit index $j$, a checkpoint at $j-s$ is a [short witness](DOUBLE.md). The checkpoints below require hindsight or a saved history. The online decision uses the first zero directly.

| $k$ | $p$ | $a_1$ | First zero | LL steps | Checkpoint at $j-s$ | Remaining steps $s$ |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 31 | −126 | 27 | 29 | 865849247 | 6 |
| 7 | 127 | −510 | 114 | 125 | 157531919819167732187681574699417918489 | 30 |

At $p=8191$ the full scan through 8,187 gave no zero. For $k=13,17,19,31$ I also verified a [previously published divisor](https://www.doublemersennes.org/history.php) $q$ each and checked the final residue modulo $q$. The trace index $2^{p-4}$ reduces modulo $q^2-1$ since the roots lie in $\mathbb F_{q^2}^\times$. All four residues were outside $\{0,-2,2\}$, inconsistent with any earlier hit. These modular checks use known factors. For $k=61$ only the parameters were computed. There is no conclusion about that candidate.

## 4. Is the eleven-step result repeatable?

[Four matched GMP runs](results/gauss_screen.csv) used every prime from 13 through 4096 and eight larger controls, the largest 19949. Each run tested the same 567 exponents. Ordering reversed on alternate runs. The comparison includes symbol checks and fallbacks. The new test agreed with ordinary Lucas–Lehmer in every row.

| Path at $h=1$ | Count | Outcome |
|---|---:|---|
| Elementary order bound | 14 | Prime |
| Deadline exhausted | 252 | Composite |
| Ordinary LL fallback | 301 | Six prime, 295 composite |

The gain across one pass was 288 of 1,156,525 recurrence steps, about 0.025%. The mean times were 0.9080 s for the new test and 0.9054 s for LL. The new test took slightly longer on each run. Timings cannot be extrapolated to a GPU. The largest savings were 11 at 127 and 6 at 4423. An unconditional 11-step cutoff already fails at 31.

At $p=127$ I tried [all $h=1$ through $4096$](results/gauss_gain.csv). There were 1,992 eligible inputs, with exactly two saving eleven steps, $h=1$ and $511$. They obey an algebraic identity. Write $h'=h(4Ph^2-3)$. Then $a_{h'}=a_h^3-3a_h$, the trace of $z^3$ when $a_h$ is the trace of $z$. The sign of $h'$ is irrelevant. At $P=-127,h=1$, $h'=-511$. Cubing preserves a power-of-two order. Both hits are therefore the same order example.

For a prime $N$, the exact gain distribution over the **entire** nonzero field is simple. At gain $g=p-d$, the norm-one group has $2^{d-1}$ elements of exact order $2^d$, for $2\le d\le p-1$. Pairing inverses gives $2^{d-2}$ traces. Each such trace has $a+2$ a nonzero square by the identity in §2, hence exactly two preimages $h$ because $P$ is square. Their discriminant is nonsquare. Thus

$$
\#\{h:J=-1,\ \text{gain}=g\}=2^{p-g-1},\qquad 1\le g\le p-2.
$$

[Full enumeration](results/gauss_distribution.csv) matched every count at 13, 17 and 19. Among uniformly sampled eligible multipliers, the fraction saving at least eleven steps is $(2^{p-11}-2)/(2^{p-1}-2)$, about one in 1,024 at $p=127$. This is a calibration, with no randomness assumption for the particular value $h=1$ or the short interval used above. Blind search for a quarter-depth hit would require exponential work on average.

## 5. What direct formulas can be ruled out?

To go backwards from zero, a first preimage is $2^{(p+1)/2}$ since its square is 2 modulo $N$. The next step requires a root of $F_2(X)=X^4-4X^2+2$. The following argument excludes a class of direct formulas, including arbitrary positions of the bit shifts. It concerns this intermediate root. A deep seed can produce a dense intermediate value and escape the bound.

Let $E=\mathbb Q$ or $\mathbb Q(\gamma)$ with $\gamma^2=P$, and let $h=[E:\mathbb Q]$ in this section only. Use coefficients in $\mathbb Z$ or $\mathbb Z[\gamma]$, evaluated by sending $\gamma$ to $G$. Pick arbitrary shifts $e_i\bmod p$ and set $x_i=2^{e_i}\bmod N$ for $1\le i\le t$. Consider a fraction $A(x)/B(x)$ of polynomials of total degree at most $D\ge1$, with $B(x)$ a unit modulo $N$. Bound the sums of absolute coefficient values in every embedding by $U,V$ respectively. Choose an integer $C\ge1$ with $2^C\ge U^4+4U^2V^2+2V^4$.

**Claim.** No such fraction solves $F_2=0\bmod N$ if

$$
C h(8 D h p)^t < (p-1)^{t+1}.
$$

The criterion applies also to linear sums with a shared denominator after factoring out one common shift. Only the remaining relative positions count. In particular every fixed-degree formula with a bounded number of shifts and polynomially growing coefficient sizes eventually fails, since $C=O(\log p)$.

**Proof by a small algebraic lift.** Consider the lattice of integer tuples $(k,r_1,\ldots,r_t)$ with $r_i\equiv ke_i\bmod p$, of determinant $p^t$. Write $S=\max(0,r_i)-\min(0,r_i)$ and $L=(p-1)/h$. The open, convex, centrally symmetric region $C|k|+4DS<L$ has volume $2L^{t+1}/(C(4D)^t)$. Indeed the section $S\le R$ has volume $(t+1)R^t$ by grouping on which of the $t+1$ coordinates is minimum. For minimum 0 one gets the positive cube. For each other minimum in $[-R,0]$ the remaining $t-1$ coordinates range over intervals of length $R$. Integrating over $k$ gives the stated volume.

By the [Minkowski convex body theorem](https://www.epfl.ch/labs/disopt/wp-content/uploads/2018/09/Lecture10.pdf.pdf#page=5), the strict bound supplies a nonzero lattice point inside the region. If $k=0$, the $r_i$ are multiples of $p$ with span less than $p$, impossible. Change sign to make $0<k<p$. Put $z=2^{k^{-1}\bmod p}\bmod N$ so $z^k=2$ and $z^{r_i}=2^{e_i}$. Put $\theta=2^{1/k}$ over the reals.

We need that $K=E(\theta)$ has degree $hk$ and contains no root of $F_2$. First $X^k-2$ is Eisenstein. An element $\sum_{i<k} a_i\theta^i$ with rational coefficients all of whose conjugates are real has real Fourier values at $\theta\zeta_k^j$ for all $j$. Fourier inversion gives $a_i\theta^i=a_{k-i}\theta^{k-i}$ for $0<i<k$. Linear independence leaves only $i=0$ and possibly $k/2$. Thus $\mathbb Q(\theta)$ cannot contain $\mathbb Q(\sqrt{P})$, since $P=\pm p$ for an odd prime. This proves the degree. Repeating over $E$ using $\overline{a_{k-i}}$ on the right gives the same restriction by independence over $E$. Hence every element of $K$ with all conjugates real lies in $E(\sqrt 2)$.

The polynomial $F_2$ is Eisenstein at 2 and has four real roots. They generate a cyclic quartic field. Indeed for a root $x$, put $s=x^2-2$, $y=s/x$. Then $s^2=2$, $y^2=2-s$, and the automorphism sending $x$ to $y$ sends $s$ to $-s$ and $y$ to $-x$. Such an order-four automorphism is impossible in a subfield of the multiquadratic field $E(\sqrt2)$.

Now substitute $\theta^{r_i}$ and multiply both polynomials by $\theta^{-D\min(0,r_i)}$. The resulting algebraic integers $A',B'$ have powers of $\theta$ between 0 and $DS$. Their reductions under $\theta\mapsto z$, $\gamma\mapsto G$ share an invertible scale. This map from the order generated by $\theta,\gamma$ is well-defined by the monic relations and the degree just proved. In particular $B'\ne0$. The algebraic integer

$$
W=A'^4-4A'^2B'^2+2B'^4
$$

is nonzero by the field argument. If the modular equation held, the quotient of the order by multiplication by $W$ would surject onto $\mathbb Z/N$. Its index is the absolute field norm of $W$, hence a multiple of $N$, even when $N$ is composite. Yet each conjugate has absolute value at most $2^{C+4DS/k}$. The norm is at most $2^{h(Ck+4DS)}<2^{p-1}<N$, a contradiction.

**Numerical consequences.** For $t$ signed powers of two use $U=t,V=1,D=1$. Allowing terms to be multiplied by $G$ or 1 uses $U=t\sqrt p$ and $h=2$. The [integer calculation](results/shift_bounds.csv) gives the following sufficient exclusions. Beyond these counts the argument gives no verdict.

| Exponent $p$ | Signed powers of two excluded through | Mixed signed shifts of 1 and $G$ excluded through |
|---|---:|---:|
| 521 | 2 | 0 |
| 136,279,841 | 7 | 5 |
| 150,000,001 | 7 | 5 |
| $2^{61}-1$ | 18 | 13 |

This explains why a useful next test should allow dense inputs, increasing degree or different arithmetic. [The local loss experiment](TENSOR_LOSS.md) instead compares two branch choices directly in the witness tensor.

## Reproduction

~~~sh
sh tools/build_cpu.sh
build/gauss_probe > build/gauss_scale.csv
build/gauss_screen > build/gauss_screen.csv
python3 exponent_seed.py 31 127 8191
python3 gauss_study.py build --screen build/gauss_screen.csv
python3 shift_bound.py > build/shift_bounds.csv
python3 tensor_loss.py > build/tensor_contrast.csv
python3 -m unittest -q
~~~

The [tests](test_exponent.py) include independent Jacobi comparisons, small lattice enumeration and an exact determinant for a compressed norm. They check examples and implementation details. They are not a formal verification of the general proof.
