# One tensor identity that selects primes and produces their witnesses

15 December 2026 · Research draft · [Generator](twin_tensor.py) · [Reproduction code](study_twin.py) · [Exact checks](test_twin.py)

## A one-parameter example

For $t\ge0$ an integer, put
$$
n=30t+13,\qquad m=9\cdot2^n,\qquad w=345946302,
\qquad F_0(X)=X,\quad F_{i+1}(X)=F_i(X)^2-2 .
$$

My construction gives the exact identity
$$
\boxed{\quad H(t)=\gcd(m^2-1,F_{n-2}(w))
=\prod_{\substack{\epsilon=\pm1\\m+\epsilon\ \mathrm{prime}}}(m+\epsilon).\quad}
$$

Every nonempty output comes with a rank-one tensor projector given below. The product is 1 when neither neighbor is prime. If $H=m^2-1$, both neighbors are prime. Otherwise $H>1$ is itself a prime. The separate outputs are $\gcd(H,m-1)$ and $\gcd(H,m+1)$ with the units discarded. A single 29-bit seed suffices throughout this family.

| $t$ | $n$ | Prime outputs |
|---:|---:|---|
| 0 | 13 | 73,727 |
| 1 | 43 | 79,164,837,199,871 and 79,164,837,199,873 |
| 2 | 73 | None |

The identity selects from two specified integers. It does not guarantee a prime for every input. It avoids both the guess for a polynomial from [the previous experiment](NORMS.md) and expansion of the enormous norm. It still takes $n-2$ successive modular squarings with subtraction to evaluate the determinant by the method here. The fixed seed is a full-depth witness for every prime output. The near-quarter witness below costs a long initial computation to obtain.

**Prior work.** Zhi-Hong Sun's [Primality tests for numbers of the form $k\cdot2^m\pm1$, Theorems 3.1 and 5.2–5.4](https://www.mathstat.dal.ca/FQ/Papers1/44-2/quartzhihongsun02_2006.pdf) gives Lucas criteria and simultaneous tests for particular twin families. The underlying primality mechanism is classical. I used the common integral tensor and its local reductions, inspired by [arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/README.md), to express all four possible outcomes by one support calculation and to obtain the joint projector. Neither the ERH nor abc claim is an assumption. The derivations below have no priority claim, external peer review or formal verification.

## The joint tensor

Use the larger family
$$
n\ge3,\quad C=2^n,\quad 1\le k\le C-3\text{ odd},\quad
m=kC\equiv39\text{ or }60\bmod231.
$$
Let $V_0(a)=2,V_1(a)=a,V_{i+2}(a)=aV_{i+1}(a)-V_i(a)$. Set $w=V_k(9)$ and $j=n-2$. The special case $k=9,n=30t+13$ has $m\equiv39\bmod231$ by direct reduction, and $V_9(9)=345946302$. The code can reduce $w$ modulo $B=m^2-1$ while computing the binary recurrence.

Take multiplication tensors on two integral algebras
$$
D=\mathbb Z[S]/(S^2-1),\qquad A=\mathbb Z[X]/F_j(X).
$$
Contract the first by $m+S$ and the second by $X-w$. The first matrix is $\left(\begin{smallmatrix}m&1\\1&m\end{smallmatrix}\right)$ with determinant $B$. The second has determinant $R=F_j(w)$ since its degree is even. Over the tensor product, impose **both** annihilator relations. The resulting quotient is
$$
(D/(m+S))\otimes_\mathbb Z(A/(X-w))
\ \simeq\ (\mathbb Z/B)\otimes_\mathbb Z(\mathbb Z/R)
\ \simeq\ \mathbb Z/\gcd(B,R).
$$
Substitution $S=-m, X=w$ proves the first isomorphism. This is an intersection of supports. Merely taking a Kronecker product of the two contracted matrices would produce a singular matrix when either factor is singular, which is the wrong condition.

### Why exactly the primes survive

Suppose an odd prime $q$ divides $B$ and $R$. In a splitting field write $w=z+z^{-1}$. Since $F_j(w)=z^{2^j}+z^{-2^j}=0$, $z$ has order $2^{j+2}=C$. Frobenius fixes or inverts $z$, so $q\equiv\pm1\bmod C$. It divides exactly one of $N_\epsilon=m+\epsilon$. A nontrivial cofactor would also be $\pm1\bmod C$, forcing $N_\epsilon\ge(C-1)^2$. Both candidates are strictly smaller. Thus $q=N_\epsilon$. Since the neighbors are coprime and this neighbor is prime, it occurs exactly once in the gcd.

Conversely take $p=m+\epsilon$ prime. The two congruence classes imply $m\equiv4\bmod7$ and $m\equiv5$ or $6\bmod11$. Quadratic reciprocity gives
$$
(11/p)=-1,\qquad (7/p)=-\epsilon,\qquad (77/p)=\epsilon .
$$
Indeed $m+1$ is a nonsquare modulo both 7 and 11. The number $m-1$ is a nonsquare modulo 7 and a square modulo 11, and the reciprocity sign changes at $p=m-1$.

Take a root $\alpha$ of $Y^2-9Y+1$ modulo $p$ in its splitting field. The discriminant is 77, so $\alpha^p=\alpha^\epsilon$. The identity $(1+\alpha)^2=11\alpha$ gives
$$
-1=11^{(p-1)/2}=(1+\alpha)^{p-1}\alpha^{-(p-1)/2}
=\alpha^{-(p-\epsilon)/2}.
$$
For the last equality the first factor is 1 for $\epsilon=1$ and $\alpha^{-1}$ for $\epsilon=-1$. Therefore $(\alpha^k)^{2^{n-1}}=-1$. Its trace $w=\alpha^k+\alpha^{-k}$ is a root of $F_j$, exactly as required. This proves both signs, with no primality assumption on the other neighbor.

### The forced witness

Over $\mathbb Z/H$ when $H>1$, define
$$
Q(X)=\frac{F_j(X)-F_j(w)}{X-w}
=\prod_{i=0}^{j-1}(F_i(X)+F_i(w)),\qquad
\boxed{E(S,X)=\frac{1-mS}{2}\ \otimes\ \frac{Q(X)}{Q(w)}.}
$$
The quotient defining $Q$ is an integral polynomial identity. Its denominator after normalization is $Q(w)=F'_j(w)=2^j\prod_{i<j} F_i(w)$, a unit at every prime dividing $H$. An earlier zero could only go to $-2$, then 2, then remain 2 in odd characteristic. This observation also gives separability.

The first factor evaluates to 1 at $S=-m$, and the second to 1 at $X=w$. Multiplication by $m+S$ or $X-w$ kills $E$. Consequently for every polynomial $f$, $fE=f(-m,w)E$, so $E^2=E$ and its image is free of rank one over $\mathbb Z/H$. The identity works even when $H$ is the product of the two primes. The actual output stores only the modulus and trace. [Small dense tests](test_twin.py) reconstruct the projector, square its full matrix, and check the trace and both annihilators.

## A short witness for either sign

A single pass can save $u=F_{n-r}(w)\bmod B$ and continue for $r-2$ steps to compute $H$. For every prime output, $F_{r-2}(u)=0$ modulo that prime. To verify a supplied $u$ independently at this shorter depth we must exclude proper divisors of both signs modulo $2^r$. The plus side uses the [positive-residue](QUARTER.md) and [negative-residue](NORMS.md) arguments. Here is my extension for the minus side.

### Minus-side divisor lemma

Use exactly the bounds of [the previous descent](QUARTER.md#2-divisor-exclusion). With $k$ odd, $1\le k<2^b$, let
$$
3r\le n,\quad M=4r-n,\quad L=\lfloor(M-b)/2\rfloor-1\ge1,\quad J=\lceil r/L\rceil,\quad
M\ge b\max(J,2)+3,\quad 2^M>J+1 .
$$
Write $x=2^r,y=k2^{n-3r}$, so $m=x^3y$. If $m-1$ has a nontrivial proper divisor congruent to $\pm1\bmod x$, then the factorization is the difference of squares or the difference of cubes, up to ordering. Conversely these exceptions do supply such divisors when $m$ is a square or cube.

**Proof.** The two factors have opposite signs modulo $x$. Write them as $xu+\delta,xv-\delta$, where $\delta=\pm1$, $1\le u\le v$. Expansion gives
$$
v-u=xh,\qquad uv+\delta h=xy.
$$
If $h=0$ we have the square case. Otherwise $h>0$. Put $\lambda=x/y=2^M/k$, $A=\sqrt\lambda h$ and
$$
b_{-1}=\sqrt\lambda y,\quad b_0=u,\qquad b_{i+1}=b_{i-1}-A b_i.
$$
The initial inequality $b_{-1}>b_0$ follows from $xy-u^2=(xu+\delta)h>0$. Direct substitution gives the alternating invariant
$$
b_{i-1}^2-A b_{i-1}b_i-b_i^2=(-1)^i\delta h .
$$
As in the plus case divide odd-index terms by $\sqrt\lambda$ to get $a_i$ and leave even ones unchanged. Now $a_0=u,a_1=y-hu$. The recurrence alternates between subtraction of $h a_i$ and $\lambda h a_i$ from $a_{i-1}$. Thus $k^{\lfloor i/2\rfloor}a_i$ is integral for $i\ge0$. For nonzero adjacent terms with $0\le i\le J$ this gives
$$
A|b_{i-1}b_i|\ge8h
$$
since the lower bound for $i\ge1$ is $h2^M/k^i$, and the initial pair gives at least $\lambda h$.

For positive adjacent terms this forces $b_{i-1}/b_i>7A/8>2^L$ by the invariant. A first negative term $b_{i+1}$ through index $J$ is impossible. Indeed $b_{i-1}b_{i+1}=b_i^2+(-1)^i\delta h$, so $A b_i|b_{i+1}|<8h/7$, contradicting the adjacent bound. If all terms stay positive through $J$, then $b_J<b_{J-1}<x2^{-LJ}\le1$. The invariant would give $A b_{J-1}b_J<1+h$, again impossible.

At the first zero $b_\ell$ we have $1\le\ell\le J$, $b_{\ell-1}=\sqrt h$, $\delta=(-1)^\ell$. Reversing gives $\sqrt\lambda y=\sqrt h U_\ell$ with $U_0=1,U_1=A,U_{i+1}=A U_i+U_{i-1}$. For $Z=A^2$, write $U_{2d}=R_d(Z), U_{2d+1}=A P_d(Z)$. Expanding the recurrence gives $U_i=\sum_s\binom{i-s}{s}A^{i-2s}$ over $0\le s\le i/2$. Both polynomials are monic with positive coefficients, constant terms 1 and $d+1$. Since $v_2(Z)\ge M$, $2^M>J+1$, their 2-adic valuations are 0 and $v_2(d+1)$ respectively. For $d\ge1$ each exceeds $k(d+1)$ since $Z>8k$.

If $\ell=2d$, $y=cR_d$ with $c=\sqrt{h/\lambda}$ rational. Its squared denominator reduces to a power of two, and $v_2(c)=v_2(y)\ge0$, so $c$ is integral. Then $y=k2^{v_2(c)}\le kc$, a contradiction. If $\ell=2d+1$, then $y=h^{3/2}P_d$ makes $\sqrt h$ integral, and $y\le k h^{3/2}(d+1)$ by the valuations. This excludes $d\ge1$. Only $\ell=1$ remains, giving $u=\sqrt h,\ y=u^3,\ \delta=-1$ and the factor $xu-1$. The converse follows by factoring $m-1$ and using $3r\le n$.

In the generator $m\equiv4\bmod7$ already rules out cubes. The class $m\equiv39\bmod231$ also rules out squares modulo 11. The verifier explicitly checks the exceptions. A [direct check](study_twin.py) covered 34,403,783 potential divisors of $m-1$ over 397 parameter pairs, including 49 square cases and 28 cube cases, with no other hits. This finite check is independent of the descent argument.

## What ran

The small reference sweep covered **all 567 admissible pairs through $n=16$**. Trial division confirmed 371 with neither sign prime, 83 with only minus prime, 88 with only plus prime, and 25 with both prime. These include all four outcomes of the support identity.

For the larger [search](results/twin_search.csv), at each exponent I formed both residue progressions for odd $k$, 150,000 entries per progression. I removed pairs with either member divisible by a prime up to 200,000. I scanned the rest in increasing $k$ until the packed determinant returned both members, or until exhaustion. No probable-prime oracle supplied a candidate. Each successful pair was checked again by the Python code. I separately verified the plus sign by Proth's theorem and the minus sign by powering in a quadratic algebra with a different Lucas parameter. This is arithmetic cross-checking, not an external review of the mathematics.

| $n$ | First $k$ yielding both signs | Digits each | Pairs evaluated after sieve | Short verification steps per prime |
|---:|---:|---:|---:|---:|
| 256 | 615,183 | 83 | 74 | 82 |
| 512 | 131,223 | 160 | 15 | 150 |
| 768 | 2,150,817 | 238 | 278 | 219 |
| 1,024 | 555,543 | 314 | 72 | 285 |
| 1,536 | 7,286,997 | 470 | 891 | 423 |
| 2,048 | No pair in this sample | — | 8,584 | — |

The [ten short witnesses](results/twin_witness.csv) include all inputs for standalone verification. For example the 470-digit pair starts with $V_{7286997}(9)$ computed modulo $B$ by binary doubling. The producer runs 1,111 steps to obtain the short input and 423 more to select the pair. An independent verifier supplied that input checks just the 423. Neither the family nor any of these primes is claimed to be a first discovery.

[The native timing comparison](results/twin_timing.csv) used six alternating orders for each of 15 inputs on an Apple M4, with both methods computing the initial trace and final decisions. The median ratio of packed time to two separate same-seed GMP tests was **1.233**. The larger modulus outweighed the reduction in iteration count. The reference implementation does not attempt to beat specialized prime-search software. There is no demonstrated speedup in the first test.

### Record-size check

I tested the constant-seed family at $n=136279843+30i$ for $0\le i<64$. The [128 numbers](results/twin_record.csv) have 41,024,322 to 41,024,891 digits, above the [GIMPS reference](https://www.mersenne.org/primes/) of 41,024,320 digits. Two independent implementations sieved both signs through $2^{24}$. They matched on 110 composites. The [native screen](results/twin_deep.csv) checked the first pair through $2^{30}$, including 54,400,027 odd primes, and found one more factor,
$$
266198243\mid 9\cdot2^{136279843}+1 .
$$
Thus 111 are certified composite and 17 are unclassified. In particular $9\cdot2^{136279843}-1$ has no prime divisor through $2^{30}$ in this check. That is weak evidence at this size. The sieve is conventional modular arithmetic. It did not evaluate the full tensor determinant or produce a short root for any of the record-scale candidates. I did not establish prior search status, reserve assignments, submit results, or pay for computation.

For the first pair the seed $345946302$ is already available, but $r=34,074,090$ still leaves **102,205,753** steps to construct $F_{n-r}(w)$ and **34,074,088** steps to check it. The specific unsolved target is an inexpensive evaluation of that projected root, or another certificate of equivalent strength, without paying for the initial steps. Reusing a common seed does not reuse its long modular trajectory when the modulus changes.

## Reproduction

From the repository root, the search and audit commands rewrite the corresponding result files. The full search includes the unsuccessful 2,048-bit sweep. Timing values will vary.

~~~sh
sh tools/build_cpu.sh
python3 study_twin.py search 256 512 768 1024 1536 2048
python3 study_twin.py audit
build/twin_screen > results/twin_deep.csv
python3 record_twin.py
python3 -m unittest -q
~~~

The three small examples require only Python.

~~~python
from twin_tensor import constant
for t in range(3):
    print(t, constant(t))
~~~
