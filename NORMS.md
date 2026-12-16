# A primality witness from opposite roots

15 December 2026 · Research draft · [Implementation](norm_witness.py) · [Experiments](study_norm.py) · [Tests](test_norm.py)

**Main result.** On the [near-quarter Proth family](QUARTER.md) after removing the cube cases, I get a stronger restriction on a hypothetical composite. At the chosen depth, every prime divisor would force the roots of the trace polynomial to occur in opposite pairs under Frobenius. We can make the multiplication tensor singular with a polynomial that cannot vanish at both members of any pair. If we succeed, the candidate is prime.

This gives a deterministic certificate and an explicit way to test it. It does **not** yet give a fast method to find the certificate. A search with 61,440 prescribed inputs had zero hits. A different experiment produced 83 distinct small primes by constructing the number and the certificate together. No record prime, large-scale primality result or tenfold gain in the initial test is claimed.

## 1. The idea taken from arithmetic tensor geometry

I used the strategy in the [arithmetic tensor geometry manuscript](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/README.md) and the [ERH draft, §§2.5–2.6](https://4unitmaths.com/erh-openai.pdf#page=11). Choose one integral tensor. Prove a constraint on its reductions that holds at every possible prime of interest. Find a global property that contradicts all those local constraints at once. The [abc draft](https://github.com/openai/math/blob/main/preprints/The-abc-conjecture-December-11-2026/README.md) also motivates keeping track of which primes occur separately from how many times each occurs. That distinction matters for the square exception below.

Here the tensor is multiplication in an integral algebra with the output multiplied by a polynomial. The local data are the dimensions and multiplicities lost upon reduction. The [functional calculation](TENSOR_LOSS.md) connects them to the width-one tensor functional. Frobenius and elementary algebra suffice to prove the certificates below. No result about the truth of ERH or abc, or any unverified theorem from those drafts, is assumed. These are working arguments without a priority claim, external review or formal verification.

## 2. A second forbidden residue class

Use the hypotheses and notation of [the positive-residue lemma](QUARTER.md#2-divisor-exclusion). In full, take
$$
N=1+k2^n,\quad 1\le k<2^B,\quad k\text{ odd},\quad x=2^r,\quad 3r\le n,
$$
$$
M=4r-n,\quad L=\lfloor(M-B)/2\rfloor-1\ge1,\quad J=\lceil r/L\rceil,\quad
M\ge B\max(J,2)+3,\quad 2^M>J+1.
$$

**Claim.** There is no nontrivial proper divisor of $N$ congruent to $-1\bmod x$, even in the cube case.

If there were one, its cofactor would have the same residue. Write
$$
N=(xu-1)(xv-1),\quad 1\le u\le v,\quad y=k2^{n-3r}.
$$
Expansion gives $u+v=xw$ and $uv-w=xy$ with $w$ a positive integer. Set
$$
\lambda=x/y=2^M/k,\quad A=\sqrt{\lambda}\,w,\quad
b_{-2}=v,\quad b_{-1}=\sqrt{\lambda}\,y,\quad b_0=u,\quad
b_{i+1}=A b_i-b_{i-1}.
$$
The initial terms obey the recurrence. Its invariant has the opposite sign from the earlier proof,
$$
b_{i-1}^2+b_i^2-A b_{i-1}b_i=-w,\qquad b_{i-1}b_{i+1}=b_i^2+w.
$$
All terms remain positive. Divide odd-index terms by $\sqrt\lambda$ and leave even-index terms unchanged, calling the results $a_i$. The recurrence alternates between coefficients $w$ and $\lambda w$, starting with $a_0=u,\ a_1=wu-y$. Thus $k^{\lfloor i/2\rfloor}a_i$ is integral for $i\ge0$.

For $1\le i\le J$ the two adjacent denominator exponents sum to $i-1$. Hence
$$
A b_{i-1}b_i=\lambda w a_{i-1}a_i\ \ge\ w2^M/k^i\ \ge\ 8w .
$$
The same bound follows immediately for $i=-1,0$ since $a_{-2},a_{-1},a_0$ are positive integers. The first invariant now implies
$$
b_{i-1}/b_i+b_i/b_{i-1}\ge 7A/8 .
$$

For any adjacent pair, the larger term is at least $7A/8-1$ times the smaller. This factor exceeds both $A/2$ and $2^L$ since $A>2^{(M-B)/2}\ge4$. A local minimum, including a tie, is impossible at indices $-1$ through $J-1$. Its neighbors would sum to more than $A$ times the minimum. Since $v\ge u$, we must have $b_{-1}>b_0$, and the sequence keeps decreasing through $b_J$. Thus $b_J<b_{J-1}<x2^{-LJ}\le1$. But then
$$
8w\le A b_{J-1}b_J=b_{J-1}^2+b_J^2+w<2+w\le3w ,
$$
a contradiction.

Combine this with the earlier positive-residue lemma after removing $3\mid n$ with $k$ a cube. **For a composite candidate, every prime divisor $q$ avoids both signs modulo $2^r$.** The depth stays $r=34,079,863$ for $n=136,279,842$, $B=23$. I directly tested 17,201,916 potential negative-residue divisors across 397 admissible $(n,k)$ pairs, $24\le n\le84$ and odd $k<32$, at the first sufficient depth. There were no exceptions.

## 3. How a composite forces opposite pairs

Write $F_0=X$, $F_{j+1}=F_j^2-2$, $C=2^{j+2}$. For $j\ge1$ take $A_j=\mathbb Z[X]/F_j$ and let $R_j(h)$ be the determinant of multiplication by $h$ in $A_j$. This equals the product of $h(\xi)$ over roots of $F_j$. Over any odd residue characteristic $q$ the roots are distinct and are precisely
$$
\xi=z+z^{-1},\qquad z\text{ of order } C ,
$$
with $z$ and $z^{-1}$ giving the same root. Indeed $F_j(\xi)=z^{2^j}+z^{-2^j}$, and counting gives the full $2^j$ roots.

Frobenius sends $z$ to $z^q$, so all orbits have length
$$
f=\min\{m\ge1\mid q^m\equiv\pm1\bmod C\}.
$$
This is a power of two. In the group of odd residues modulo $C$ up to sign, the unique element of order two is represented by $1+C/2$. To see this, an odd square cannot be $-1\bmod 8$, and the four solutions of $u^2=1\bmod C$ are $\pm1,\pm(1+C/2)$ by the valuations of $u-1,u+1$. Thus **whenever $f>1$, the halfway Frobenius maps every $\xi$ to $-\xi$**.

On each orbit the valuations $v_q(h(\xi))$ agree in the unramified splitting ring. The [local functional](TENSOR_LOSS.md#1-exact-loss-on-the-multiplication-tensor) therefore loses at least $f(1-1/q)$ from its exponentiated value $2^j$ whenever it loses anything. The nullity modulo $q$ is a multiple of $f$. For a nonzero determinant $v_q(R_j(h))$ is also a multiple of $f$. The pairing gives extra information even if the loss is even.

At $j=r-2+e$ with $e\ge0$, every prime divisor of a composite in §2 would have $2^{e+1}\mid f$. Indeed $s=\max(v_2(q-1),v_2(q+1))<r$ and each squaring increases the larger valuation by one, giving $f=2^{j+2-s}$.

## 4. Three sufficient certificates

All require the bounds and cube exclusion in §2. Each failed check leaves primality unresolved unless a proper divisor was found.

* **Nullity.** Compute $F_j\bmod h$ by iterated squaring, then the polynomial gcd with monic $h$ modulo $N$. Use only unit leading coefficients, returning a proper factor of $N$ if one fails to invert. A completed gcd specializes to the same degree at every $q\mid N$. That degree equals the nullity because $F_j$ is separable. If it is not divisible by $2^{e+1}$, this proves primality.
* **Valuations.** At $e=0$, for nonsquare $N$, compute $R=R_j(h)\bmod N^2$. If $N\mid R$ and $\gcd(R/N,N)=1$, then every $q\mid N$ occurs in the actual determinant with exactly its multiplicity in $N$. If $N$ were composite those multiplicities would all be even, an impossibility.
* **Opposite roots.** At $e=0$, arrange that $h$ cannot vanish on both $\xi$ and $-\xi$ for any $q\mid N$. Then **$\gcd(N,R_j(h))>1$ proves primality**. A shared prime forces a root, and its opposite would be forced on every composite. A proper gcd under these hypotheses would contradict the proof and should trigger an implementation audit.

Two concrete choices implement the last test. A quadratic $X^2-sX+t$ with $\gcd(s,N)=1$ works because the difference at opposite inputs is $-2s\xi\ne0$. Update its root sum and product simultaneously by
$$
(s,t)\longmapsto(s^2-2t-4,(t+2)^2-2s^2).
$$
After $j$ steps the second coordinate is the determinant modulo $N$.

For $j\ge2$, take $h=X-a-bF_{j-1}(X)$. Here $h(\xi)-h(-\xi)=2\xi$. Its degree can be $2^{j-1}$, but just two coordinates suffice. With $u^2=2$, iterate $a+bu\mapsto(a+bu)^2-2$ for $j-1$ steps modulo $N$, obtaining $A+Bu$. In the fiber $F_{j-1}(X)=u$, the product of $X-a-bu$ over the roots is $F_{j-1}(a+bu)-u$, since the degree is even. Multiply the results at both signs of $u$ to get
$$
R_j(h)=A^2-2(B-1)^2 \pmod N .
$$
This identity uses the quadratic algebra formally and needs no supplied square root of two. [The code](norm_witness.py) also handles general norms by replacing $h(X)=E(X^2)+X O(X^2)$ with $E(Y+2)^2-(Y+2)O(Y+2)^2$ and repeating to depth zero.

### A case where the pairing matters

Take $n=128,k=295,r=42$ and the following quadratic coefficients.

    s = 18945911222851956675369379078007094815349
    t = 55276231667310863084445834556261283844145

The gcd has degree two and $R_{40}\equiv0\bmod N^2$, so both of the first checks fail to certify. The opposite-root check certifies $295\cdot2^{128}+1$. The second polynomial construction works too, with $a=77497820886962704436920013225072692113167,\ b=7$. These are controlled examples. I used the expensive prefix $z=3^{k2^{n-r}}\bmod N$ to construct the first two roots $z+z^{-1}, z^3+z^{-3}$. The second example also used the penultimate trace. This is not a shortcut for generating them.

## 5. Why a bigger witness space alone is insufficient

[The seeded run](results/norm_proth.csv) used 160 candidates with $n=128,192,256,384,512$, prefiltered by primes through 1024. The standard base-3 Proth test proved ten prime. Both the nullity and valuation tests certified those ten from $(X-(z+z^{-1}))(X-2)$, and neither certified any of the 150 composites. The prefix described above was paid every time.

[The unseeded run](results/norm_unseeded.csv) used the same candidates. For each I tried 128 linear and 128 quadratic polynomials from §6, plus 128 polynomials $X-a-bF_{j-1}$ with $1\le a\le16,\ 1\le b\le8$. None of the 61,440 determinants shared a prime with the candidate. Of these, 3,840 attempts were on the ten primes. Under the opposite-root criterion a failure on a composite is mathematically forced. These probes are searches for positive certificates, and do not reject a number on a miss.

There are two precise obstacles.

1. **Random choice.** Fix a prime $N$, fix the nonconstant coefficients of any polynomial and draw its constant coefficient uniformly modulo $N$. Each of the $2^j$ roots can force at most one value of that coefficient, even if the root is in an extension. The success probability is at most $2^j/N$. For the record interval $j=34,079,861$, it is below $2^{-102199981}$. This bound applies to that sampling rule only. It says nothing about coefficients constructed from a special identity involving $N$.
2. **Symmetric compression.** If $h=g(F_t(X))$ with $1\le t<j$, every root of $F_{j-t}$ has $2^t$ preimages. Therefore $R_j(h)=R_{j-t}(g)^{2^t}$, and the nullity also multiplies by $2^t$. This saves work while destroying the odd loss needed at the base depth. Adding an $X$ term as in §4 breaks that symmetry, but the two-coordinate evaluation still has $j-1$ dependent iterations. A step in the quadratic algebra costs more than a scalar square.

## 6. Constructing the integer and its certificate together

Here the input need not be Proth. Pick two integer polynomials $h_1,h_2$ with nonzero norms at depth $j$. Compute
$$
H=\operatorname{oddpart}\gcd(R_j(h_1),R_j(h_2)).
$$
For each odd prime $q$ the valuation in the gcd is the minimum of two multiples of the same $f$, hence a multiple of $f$. Thus $H$ is a product of blocks $q^f$, each at least $C-1$ and congruent to $\pm1\bmod C$. This also works with just one nonzero norm. A gcd is useful because the individual norms grow so fast.

If $1<H<(C-1)^2$ and $H$ is nonsquare, it is prime. There is only one block and $f>1$ would be even. **The nonsquare check matters.** For example $F_2$ and $h=X^2+1$ give $R_2=49$ with $C=16$ and orbit size two at 7. A congruence alone is also insufficient. For example $33\equiv1\bmod32$ is composite and has no such norm provenance at $C=32$.

**Extension through the cube bound.** For nonsquare $1<H<(C-1)^3$ a composite must have exactly two blocks. Each is less than $(C-1)^2$. With $\sigma=\pm1$ the residue of $H$ modulo $C$, absorbing the signs gives
$$
\sigma H=(1+CX)(1+CY),\qquad X,Y\in\mathbb Z,\quad 0<|X|,|Y|<C .
$$
Then $L=(\sigma H-1)/C=X+Y+CXY$. Try the at most four integers $s\equiv L\bmod C$ with $|s|<2C$. For each, solve the quadratic with sum $s$ and product $(L-s)/C$ by testing its discriminant for a square. An integer solution yielding a nontrivial factor proves compositeness. If none exists, $H$ is prime. This takes a bounded number of integer square roots **once the gcd has been obtained**. The public function `collision` computes that gcd from the parent polynomials. The lower-level classifier requires this provenance.

[The sweep](results/norm_collisions.csv) used depths 3 through 12. At each depth I split 128 parents by alternating indices and paired each even index with every odd index within each family. Linear parents were $X-a$ with odd $a\ge3$, keeping distinct squarefree parts of $a^2-4$. Quadratics were $X^2-aX+t$ with negative discriminant, keeping distinct squarefree parts of $4t-a^2$. This is a fixed small test, not a representative model of large primes. The code takes a gcd of the two side products before restricting the common factors back to individual pairs.

| Outcome | Pairs |
|---|---:|
| All pairs | 81,920 |
| Odd gcd greater than one | 3,167 |
| Certified below the square bound | 3,059 |
| Additional certifications below the cube bound | 12 |
| Split into factors | 59 |
| Perfect square | 33 |
| Outside the bound, unresolved by this rule | 4 |

Repeated certificates counted once give **83 distinct primes**, the largest 1,179,649. All passed independent trial division. For instance at $j=6$, $X^2-X+78$ and $X^2-2X+98$ give $H=301057$, inside the cube range. This generates small certified primes directly, with no Proth or Lucas–Lehmer prefix.

**Why this cannot be scaled by building bigger raw norms.** To exceed $2^{136279841}-1$ in the cube range requires $3(j+2)>136279841$ and hence $j\ge45,426,612$. Even the first linear parent gives $F_j(a)>(a-1)^{2^j}$ for $a\ge3$, by writing $a=z+1/z$ with $z>a-1$. The quadratic parents also grow exponentially in $2^j$. For a root $w$ with $|\Im w|\ge1/2$, choose $z+1/z=w$ with $\rho=|z|>1$. Then $\rho-1/\rho\ge1/2$ and $\rho\ge(1+\sqrt{17})/4$. Its norm contribution together with the conjugate is at least $(\rho^{2^j}-\rho^{-2^j})^2$. No direct expansion of either parent family is viable at that depth.

**Next mathematical target.** Seek a parametric identity giving a small common divisor, together with a proof of its exact local multiplicities, without constructing the parent norms. For the Proth case it suffices to force a nonunit in the two-coordinate formula of §4 while deriving $N,a,b$ together. A useful construction must account for the cost of producing the inputs and must avoid the full powering prefix. The present examples do not achieve this.

## 7. Separate record-size sieve

I also tested a family with an order witness built in. Put $D=2^{22}$, $b=2^{17}a$ and $N=b^D+1$ for odd $46075\le a\le46585$ coprime to 3. This is a [generalized Fermat family](https://www.primegrid.com/gfn_history.php), a well-established search type. It is the norm of $b-Y$ in $\mathbb Z[Y]/(Y^D+1)$. Every prime factor $q$ sees $b$ of exact order $2D$, hence $q=1+2Du$. This is classical order arithmetic and requires no tensor theorem.

All 171 integers have between 41,024,384 and 41,044,436 digits, exceeding the [GIMPS benchmark](https://www.mersenne.org/primes/) of 41,024,320. The [native sieve](norm_sieve.cpp) covered $1\le u\le2^{21}$, hence every possible prime through $2^{44}$. It sieved the progression by primes through $2^{22}$, leaving 142,214 primes, and tested all 24,318,594 combinations. An [independent Python run](gfn_audit.py) regenerated the progression with modular inverses and checked every combination using built-in modular powering. The two ordered hit lists agreed exactly.

* [65 factor hits](results/gfn_hits.csv) certify **55 distinct composites**. For example $167772161$ divides the number with $a=46309$.
* [116 candidates](results/gfn_candidates.csv) remain unclassified. Survival gives no primality claim. No check was made of whether others have tested these numbers.
* Each candidate is also a [Proth number](https://mathworld.wolfram.com/ProthPrime.html), since $a^D<2^{17D}$ and $a$ is odd. With $N\equiv5\bmod12$, base 3 suffices for a full test by quadratic reciprocity and Proth's theorem. The large odd coefficient $a^D$ still contributes to the powering cost. The known order $2D$ alone is far too small to prove primality.

[Median local sieve timings](results/gfn_time.csv) from three rotated runs on the Apple M4, with a common 0.0225 s setup excluded, were 4.3164 s using wide remainders, 0.8983 s using conventional Montgomery conversion, and 0.7933 s using a shared target. The last is **1.13×** the throughput of the specialized control, 5.44× that of the simple loop. These are same-program comparisons, not comparisons with production PrimeGrid software. The fast version iterates $z\mapsto z^2/B$ with $B=2^{64}$ on an unscaled input. At the end the value is $b^D B^{1-D}$. Compute the negative of the same iteration on 1 once per prime, eliminating the conversion of each input. For $q=1+h$, $2^{23}\mid h$, the inverse modulo $B$ is $1-h+h^2$.

## Reproduction

Run in the repository root. Regenerating the timing CSV replaces the local benchmark. The Python full replay takes substantially longer than the native sieve.

```sh
sh tools/build_cpu.sh
build/norm_sieve > results/gfn_hits.csv 2> results/gfn_time.csv
python3 gfn_audit.py --full
python3 study_norm.py
python3 -m unittest -q
```

No assignments were requested, no results were submitted, and no external computation was purchased.
