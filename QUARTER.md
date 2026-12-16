# A near-quarter verifier for Proth numbers

15 December 2026, Pacific time · Working proof and reproducible experiments

**Result.** A proposed witness for a prime in the [previous Proth batch](PROTH.md) can be verified in **34,079,862 modular squares**, down from 45,426,621 using the previous sufficient bound. The saving is 11,346,759 squares, or 24.98% of verification. With the current producer the combined count remains 136,279,841 squares after the seed. I have no new record prime or order-of-magnitude speedup.

The main mathematical result is an elementary exclusion of certain proper divisors of $1+k2^n$, with an explicit cube exception. It leads to [a shared witness and a tensor formula counting the primes it certifies](SHARED.md). The divisor proof is independent of the tensor functional. The arguments are research notes without external peer review, a formal verification, or a claim of priority.

## 1. The record-sized batch

For $n=136279842$, $k=6i+1$ and $1\le i\le 1048576$, the prior sieve left 127,200 candidates. I found [five more certified composites](results/proth_extra.csv) in that set. The following table gives proper divisors, with no claim that the divisors are new or prime.

| $k$ | Divisor |
|---|---:|
| 47,665 and 6,167,743 | 1,020,013 |
| 57,817 and 6,060,355 | 1,000,423 |
| 614,125 | $85\cdot 2^{45426614}+1$ |

The two pairs are collisions just outside the prior sieve. A prime $q$ shared by two candidates is coprime to 6 and divides their index difference, so $q<2^{20}$. The study checks all possible shared primes above the old cutoff by their progressions, then confirms each divisor by modular powering. A deeper ordinary sieve would also catch those four. The fifth has $k=85^3$ and $3\mid n$, so the candidate is the sum of a cube and 1. Its displayed divisor has 13,674,776 decimal digits. The 127,195 remaining candidates are pairwise coprime. Their primality is unresolved by this work. This was a local study with no assignments, external submissions or cloud compute.

## 2. Divisor exclusion

Let $n,B,r$ be positive integers, $k$ odd with $1\le k<2^B$, $t=1+k2^n$, $3r\le n$. Define

$$
M=4r-n,\quad L=\left\lfloor\frac{M-B}{2}\right\rfloor-1,\quad J=\lceil r/L\rceil.
$$

Require $L\ge1$, $M\ge B\max(J,2)+3$ and $2^M>J+1$.

**Claim.** A nontrivial proper divisor $d$ of $t$ satisfying $d\equiv1\pmod{2^r}$ exists exactly when $3\mid n$ and $k$ is a perfect cube. In that case the only such factor pair, up to order, is $1+c,1-c+c^2$ with $c^3=k2^n$.

For the batch, $B=23$ and $r=34079863$ give $M=39610$, $L=19792$, $J=1722$. In particular $23J+3=39609\le M$. [The parameter calculator](quarter_proth.py) finds the first $r$ satisfying these sufficient conditions using only small integer arithmetic. It does not claim this depth is optimal.

For context, [Lenstra](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1984b/art.pdf) and [Coppersmith, Howgrave-Graham and Nagaraj](https://dominoweb.draco.res.ibm.com/reports/rc23466.pdf) address finding divisors of general integers in a residue class. [Niwa's preprint](https://hexagonmath.org/pdf/2611.01272v2#page=1) studies a prime power **minus** one. This proof concerns a small odd coefficient times a power of two **plus** one. It derives an explicit classification in the stated range without invoking any of those results.

### Proof, part A. A rank-two recurrence from a hypothetical factor pair

Set $x=2^r$, $y=k2^{n-3r}$ and $\lambda=x/y=2^M/k$. Thus $t=1+x^3y$. If $d\equiv1\bmod x$, its cofactor is also 1 modulo $x$. Write

$$
t=(1+xu)(1+xv),\qquad 1\le u\le v.
$$

Expanding shows that $u+v=xw$ and $uv+w=xy$ for a positive integer $w$. Put

$$
C=\sqrt\lambda\,w,\quad b_{-1}=\sqrt\lambda\,y,\quad b_0=u,\quad
b_{i+1}=C b_i-b_{i-1}.
$$

The transition matrix has determinant one. Direct substitution and induction give

$$
b_{i-1}^2+b_i^2-C b_{i-1} b_i=w,
\qquad b_i^2-b_{i-1}b_{i+1}=w.
$$

At the start $b_{-1}^2=xy=uv+w>u^2$. Whenever $b_{i-1}>b_i>0$, the first identity gives $b_{i-1}/b_i+b_i/b_{i-1}>C$, hence $b_{i-1}/b_i>C-1$ and $b_{i+1}<b_i$. Also $C-1>2^L$ by the bound on $k$. If all terms through $b_{J-1}$ are positive then

$$
b_{J-1}<b_{-1}2^{-LJ}<x2^{-LJ}\le1.
$$

The second identity forces $b_J<0$ in that case. Thus there is a first nonpositive term $b_j$ with $1\le j\le J$.

### Part B. The first nonpositive term must be exactly zero

Write $a_i=b_i$ for even $i$ and $a_i=b_i/\sqrt\lambda$ for odd $i$. Then $a_0=u$ and $a_1=wu-y$ are integers. The recurrence alternates between $a_{i+1}=wa_i-a_{i-1}$ for even $i$ and $a_{i+1}=\lambda wa_i-a_{i-1}$ for odd $i$. Consequently $k^{\lfloor i/2\rfloor} a_i$ is integral for $i\ge0$.

If $b_j<0$, the first invariant at the sign change yields

$$
w\ge C|b_{j-1}b_j|
=\lambda w|a_{j-1}a_j|\ge w\frac{2^M}{k^j}>w.
$$

Here the two denominator exponents sum to $j-1$, and $2^M>k^J$. This contradiction gives $b_j=0$ and $b_{j-1}=\sqrt w$.

### Part C. Recovering the terminal case

Run the recurrence backwards. Put $U_0=1,U_1=C,U_{i+1}=C U_i-U_{i-1}$ and $Z=C^2=2^M w^2/k$. Then

$$
\sqrt\lambda\,y=\sqrt w\,U_j,\qquad
U_{2m}=R_m(Z),\qquad U_{2m+1}=C P_m(Z).
$$

Both polynomial sequences start at 1 and obey $S_{m+1}=(Z-2)S_m-S_{m-1}$, with $R_1=Z-1$ and $P_1=Z-2$. Their constant terms are $(-1)^m$ and $(-1)^m(m+1)$ respectively. Since $Z\ge\lambda>8k$, both sequences are increasing and for $m\ge1$ both exceed $(Z-3)^m>k(m+1)$. Indeed each next term is greater than $(Z-3)$ times its predecessor once the sequence is increasing, and $Z-3>5k$. The slightly stronger guess $(Z-2)^m$ would already fail for $P_2=(Z-2)^2-1$.

Use $v_2$ on rationals. Because $k$ is odd, $v_2(Z)\ge M$, and $2^M>J+1$. The constant terms therefore determine $v_2(R_m)=0$ and $v_2(P_m)=v_2(m+1)$ for the indices here.

* If $j=2m$ then $m\ge1$ and $y=A R_m$ with $A=\sqrt{w/\lambda}$ rational. Its square $wk/2^M$ has only a power of two in its reduced denominator. Since $v_2(A)=v_2(y)\ge0$, $A$ is an integer. Then $y=k2^{v_2(A)}\le kA$, contradicting $R_m>k$.
* If $j=2m+1$ then $y=w^{3/2} P_m$. Thus $\sqrt w$ is rational and hence integral. For $m\ge1$ we get $y=k2^{v_2(y)}\le k w^{3/2}(m+1)$, contradicting the lower bound on $P_m$.

Only $j=1$ remains. Then $u=\sqrt w$ and $y=u^3$. Hence $t=1+(xu)^3$, with smaller factor $1+xu$. Conversely if $3\mid n$ and $k$ is a cube, $c=2^{n/3}\sqrt[3]{k}$ is divisible by $x$ and $(1+c)(1-c+c^2)=t$. This proves the claim.

## 3. The primality certificate

Exclude the cube case first. Set $d=2^{r-1}$. A witness $a$ need only satisfy

$$
\boxed{\gcd(t,a^d+1)>1.}
$$

Any prime $q$ dividing that GCD gives order $2^r$ for $a$ modulo $q$, so $q\equiv1\pmod{2^r}$. The exclusion just proved forces $q=t$. As a result, equality $a^d\equiv-1\bmod t$ is equivalent to a positive GCD test here. An arbitrary failure gives no verdict. When $n$ is even, $k\equiv1\bmod6$, and $t$ is prime, 3 is a quadratic nonresidue since $t\equiv5\bmod12$. The known input $a=3^{k2^{n-r}}$ therefore works by Euler's criterion.

For the batch the producer still costs $102199979$ squares following $3^k$. Verification costs $34079862$. The sum is $136279841$. The shorter proof benefits a verifier who already has the witness. This does not by itself accelerate discovery.

**Why the exception is essential.** At $n=24,k=1,r=8$, all the numerical bounds hold. Yet $\gcd(2^{24}+1,3^{128}+1)=257$ and the candidate is composite. The code rejects this input family before accepting a certificate.

**Direct checks.** [The unit tests](test_quarter.py) cover all $24\le n\le84$ and all odd $1\le k\le31$ for which the bound applies, using the first admissible $r$. They scan every possible divisor $1\bmod 2^r$ up to the square root. Across 397 admissible cases and 17,201,867 trial divisors the only hits were the 28 predicted cube cases. This supports the implementation and the small examples. The proof carries the claim beyond that range.

[Shared certificates, tensor calculation, arithmetic timings and reproduction](SHARED.md)
