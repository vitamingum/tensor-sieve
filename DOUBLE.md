# Can a small index prove a double Mersenne prime?

15 December 2026 · Working note and exact tests

**Follow-up.** [The tensor construction](WITNESS.md) now produces independent witnesses for both $M_{31}$ and $M_{127}$. Its cost exceeds the original prefix. This earlier note explains why a valid witness suffices.

**There is a short verification criterion. The missing step is a fast way to produce its input.** This note gives a sufficient condition for primality, a tensor interpretation and a failed search for very simple inputs. It depends on a recent number theory preprint. I have not independently audited its formal proof or established priority for this corollary.

## Which expression has a chance?

For integer $p\ge2$, both $2^{p-1}$ and $2^{(2^{p-1}-1)}$ are prime exactly when $p=2$. If the intended expression was $2^{(2^{p-1}-1)}-1$ with odd prime $p\ge5$, then $3\mid 2^{p-1}-1$, so **7 is a proper factor**. The form with both subtractions outside the powers is more promising. Write

$$
M_n=2^n-1,\qquad n=M_p=2^p-1,\qquad D_p=M_{M_p}.
$$

A composite $n=ab$ forces $M_a\mid M_n$. Thus $p$ and $M_p$ must both be prime. That condition alone fails at $p=13$. The smaller $M_{13}=8191$ is prime and $338193759479\mid D_{13}$.

| $p$ | Outer exponent $n$ | Result independently checked here |
|---:|---:|---|
| 2, 3, 5, 7 | 3, 7, 31, 127 | All four prime by full Lucas–Lehmer |
| 13 | 8,191 | Divisor 338,193,759,479 |
| 17 | 131,071 | Divisor 231,733,529 |
| 19 | 524,287 | Divisor 62,914,441 |
| 31 | 2,147,483,647 | Divisor 295,257,526,626,031 |
| 61 | 2,305,843,009,213,693,951 | Inner exponent prime, outer status unresolved |

The [Double Mersenne search history](https://www.doublemersennes.org/history.php) supplies the four previously reported divisors. [The project](https://www.doublemersennes.org/) lists $D_{61}$ as the first unresolved case. [double.py](double.py) checks each divisor with modular exponentiation without building the huge candidate. $D_{61}$ has **694,127,911,065,419,642 decimal digits**. One dense binary residue needs 256 PiB. A fourfold reduction in iteration count by itself would leave this far beyond the hardware used here.

## A positive criterion that accepts an arbitrary witness

Let $n\ge13$ be a proven prime, $N=M_n$, $f(x)=x^2-2$, and

$$
s=\lfloor n/4\rfloor-1,\qquad F_j=f^{\circ j}.
$$

**Claim, using Niwa's divisor theorem.** If any integer $a$ satisfies $F_s(a)\equiv0\pmod N$, then $N$ is prime. Conversely if $N$ is prime such an $a$ exists. A failed witness says nothing by itself. The verifier need not establish where $a$ came from.

The input from [Yuto Niwa, *A rigidity theorem for complementary divisors of prime powers minus one*, v2, Corollary 2, 14 December 2026](https://hexagonmath.org/pdf/2611.01272v2#page=1) is that no proper nontrivial divisor of $M_n$ can be $\pm1\bmod 2^{\lfloor n/4\rfloor+1}$ under these hypotheses. The [author's record](https://hexagonmath.org/2611.01272v2) reports a Lean check. All reliance on that result is explicit here.

**Proof.** Take any prime $q\mid N$ and let $\alpha$ be a root of $X^2-aX+1$ over $\mathbb F_{q^2}$. Its other root is $\alpha^{-1}$. Then

$$
F_s(a)=\alpha^{2^s}+\alpha^{-2^s}=0
\ \Longrightarrow\ 
\alpha^{2^{s+1}}=-1
\ \Longrightarrow\ 
\operatorname{ord}(\alpha)=2^{s+2}.
$$

The roots are distinct since their order exceeds two. Frobenius fixes them individually or swaps them. Therefore $2^{s+2}$ divides $q-1$ or $q+1$. Since $s+2>\!n/4$, Niwa's bound forces $q=N$. In fact **even a nontrivial common divisor of $F_s(a)$ and $N$ would suffice**. For composite $N$ the GCD is always 1.

Conversely, for prime $N$, the norm-one subgroup of $\mathbb F_{N^2}^\times$ is cyclic of order $N+1=2^n$. Take $\alpha$ of order $2^{s+2}$ and use $a=\alpha+\alpha^{-1}$ in $\mathbb F_N$. This also counts the witnesses. Pairing each element with its inverse gives exactly $2^s$ distinct traces among $N$ residues. Random search takes about $2^{n-s}$ trials on average.

The restrictions matter. For $n=11$, $64^2-2=2\cdot2047$ even though $2047=23\cdot89$. The software refuses this exponent. For $n=13$ exhaustive enumeration gives four witnesses, exactly $2^2$.

**An elementary fallback.** Use $s=\lfloor n/3\rfloor-1$ instead. If any proper divisor is $\pm1$ modulo $X=2^{s+2}$, its complement has the opposite sign. Write the factors as $Xu+1,Xv-1$. The product gives $Xuv+v-u=2^n/X$, hence $u\equiv v\bmod X$ since $2(s+2)\le n$. If they differ then one is at least $X+1$ and the original product is at least $(X-1)(X(X+1)+1)=X^3-1>2^n-1$. Equality $u=v$ would make $2^n$ a square. This proves the weaker certificate without the preprint.

## What this saves and what it costs

Take a usual Lucas–Lehmer run from 4. Save $a=F_{n-2-s}(4)$ and supply it to a second machine. A verifier can start directly from $a$ and run only $s$ squarings with subtraction. If the final residue vanishes, the proof above works even if the source of $a$ is untrusted. The independent check still needs correct arithmetic.

| Double Mersenne | Witness $a$ | Steps used to produce it | Steps to verify | Full LL |
|---|---:|---:|---:|---:|
| $D_5=M_{31}$ | 1,570,086,542 | 23 | 6 | 29 |
| $D_7=M_{127}$ | 75,767,585,679,605,360,512,739,263,520,802,144,959 | 95 | 30 | 125 |
| $D_{61}$ | Unknown | Unknown | 576,460,752,303,423,486 | 2,305,843,009,213,693,949 |

The first two witnesses came from ordinary LL prefixes. **Total production plus verification cost stayed at $n-2$ steps.** The comparison is with independently rerunning a full LL calculation, with no speed claim against existing PRP proof systems. For the double family $s=2^{p-2}-2$ when $p\ge5$. Even the verifier still scales exponentially in the small index $p$.

The [witness experiments](results/witness.csv) check all 26 prime exponents from 13 through 127. Eight LL checkpoints succeeded. All 18 composites gave GCD 1. The prefix for $D_{13}$ also failed with GCD 1. We searched all residues expressible up to overall sign by one power of two or a sum or difference of two distinct powers, reducing exponents modulo $n$ and deduplicating. **Zero of 135,242 seeds worked**, including 40,072 on primes. The sign quotient is valid since $s\ge1$. These checks cover a tiny structured class.

A further obstruction applies to seeds obtained by powering the standard matrix. For prime $N$, the roots for trace 4 have order exactly $2^n$ by the full LL identity. A trace of the $j$th power works at the shorter depth exactly when $v_2(j)=n-s-2$. Ordinary multiplication chains starting from that matrix need at least $n-s-2$ products to get such an exponent, since each product can at most double the largest exponent reached. A different generator or a direct formula for its trace is the substantive open problem.

## The tensor connection

Set $d=2^s$ and $A_s=\mathbb Z[X]/(F_s(X))$. This is a tower of $s$ quadratic relations $x_i^2=2+x_{i-1}$ with $x_0=0$. Write $T$ for its three-leg multiplication tensor and twist its output by multiplication by $a-X$ to get $T_a$. Then

$$
\det(m_{a-X})=F_s(a).
$$

This follows from the companion matrix of the monic polynomial. The determinant has an exponential-size explicit matrix but only $s$ recurrence steps. At any odd prime $q$ the polynomial is separable. Its derivative is $2^s\prod_{j=0}^{s-1}F_j(X)$, and a root of an earlier iterate maps to $-2$, then $2$ forever. These cannot be zero in odd characteristic.

The [splitting argument](ROUND2.md#why-the-local-formula-survives-a-field-extension) applies whether or not the roots are rational over $\mathbb F_q$. For every admissible local functional at width $w>0$, normalization one and base-two logs,

$$
2^{P_q(T)/w}=d,\qquad
2^{P_q(T_a)/w}=d-1+q^{-v_q(F_s(a))/w}.
$$

Indeed at most one root of $F_s$ can reduce to the chosen scalar $a$. Only that one block can lose valuation, and the determinant gives its exact valuation. For $s\ge2$ no integer $a$ has $F_s(a)=0$ over the integers since that would require an integer square equal to 2.

**The untwisted arithmetic score misses a real distinction.** For prime $N$ the polynomial splits completely modulo $N$. For composite $N$ it has no linear factor modulo any $q\mid N$. In either case the untwisted local functional has the same value for dimension $d$. Twisting by a chosen $a$ detects a witness, but the choice of $a$ is precisely what the argument has yet to supply. Building the tensor explicitly cannot help at record sizes.

One precise research target is a construction of that scalar in substantially fewer than $3n/4$ full-size operations. A second target is a computable invariant that detects **a linear factor over the base field** and changes under extension of scalars. The splitting calculation explains why the ordinary untwisted local score is inadequate. Even free witness generation would still leave about $n/4$ verification steps here. A tenfold reduction also needs a stronger verifier or a faster step.

Run the exact examples and tests from this directory.

~~~sh
python3 double.py --double
python3 double.py
python3 -m unittest -v test_round2
~~~
