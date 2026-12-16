# Reading a distant Lucas rung

15 December 2026 · Apple M4 · [Jump arithmetic](jump_study.py) · [Symmetric tensor](symmetric_jump.py) · [Independent checks](test_jump.py)

**We can read some distant rungs exactly.** On two selected small composites, the jump gave the entire answer after 136,279,841 steps. I checked both by doing every step. On the large candidate, I can decide whether the original multiplication tensor is invertible halfway through without computing the halfway residue. That answer is the same for a prime and a composite.

I found a different tensor whose eight-dimensional multiplication matrix is **zero if the candidate is prime and invertible if composite** at the last rung. Its construction uses the small coefficient 377. The expensive part is still evaluating the last rung. The candidate $9\cdot2^{136279843}-1$ is unclassified. There is no measured whole-test speedup. These are working derivations and experiments without external review, formal verification or any claim of priority.

## 1. The target and a shortcut that really jumps

Write $N=9\cdot 2^n-1$, $n=136279843$, $w=345946302$ and
$$
 F_0(X)=X,\qquad F_{j+1}(X)=F_j(X)^2-2,\qquad x_j=F_j(w)\pmod N.
$$
The [seed proof](GENERATOR.md#why-exactly-the-primes-survive) gives $N$ prime exactly when $x_{n-2}=0$. The halfway query in [the bisection experiment](RECURSION.md) is $j=68139921$. For the Lucas polynomials $V_0=2,V_1=X,V_{i+2}=XV_{i+1}-V_i$ we have $F_j(X)=V_{2^j}(X)$.

Take any positive integer $E$ and calculate $G=\gcd(N,V_E(w)-2)$. This step uses the familiar [Lucas factor screen](ROUND2.md#1-a-matrix-that-can-use-both-neighboring-group-orders). If $G>1$, we can answer a query about $x_j$ modulo **all of $G$**, including repeated prime factors, without factoring it. Compute
$$
 t=2^j\bmod EG,\qquad t=kE+r,\quad 0\le r<E .
$$
Then
$$
 \boxed{x_j\equiv V_r(w)+k\big[V_{E+r}(w)-V_r(w)\big]\pmod G.}
$$
An even simpler implementation computes $V_t(w)\bmod G$. The displayed version keeps both trace indices below $2E$.

**Proof.** In the rank-two algebra over $\mathbb Z/G$ let $z^2-wz+1=0$. Then $z$ is a unit and $V_m(w)=z^m+z^{-m}$. The trace test gives $(z^E-1)^2=z^E(V_E(w)-2)=0$. Thus $z^E=1+u$ with $u^2=0$, so $(1+u)^k=1+ku$ and $z^{EG}=1$. Expanding the positive and negative powers at $t$ proves the formula. It also works for a determinant-one companion matrix. Replacing $t$ directly by $r$ discards the linear correction.

### Direct validation

For the smaller family $N=k_0 2^n-1$ with $w=V_{k_0}(9)$ I used $E=\operatorname{lcm}(1,\ldots,128)$, a 184-bit integer. The first two examples were deliberately selected by scanning admissible coefficients for $G=N$. The third comes from the pre-existing 768 fixtures.

| $n$ | $k_0$ | Modulus read | At rung 68,139,921 | At rung 136,279,841 |
|---:|---:|---|---:|---:|
| 43 | 2567805 | Entire $N$ | 17325471121652256825 | 21890878424483126268 |
| 73 | 130293 | Entire $N$ | 1077193039851226617989568992 | 922720288450110510250919667 |
| 253 | 3344889 | $643\cdot1259^2$ | 418453383 | 635768981 |

[Direct GMP replays](results/jump_control.csv) agreed at all six points. In the third case the uncorrected formula would have returned 586837079 at the midpoint. The first two numbers are divisible by 13 and 5 respectively. The large indices here are test queries well past the small numbers' own primality deadlines. Their short periods are why the experiment works.

On a prime in our actual family the trace comes from a root of exact order $2^n$. Hence $G=1$ for any $E$ with $v_2(E)<n$. Finding a small $E$ cannot open this route to the entire prime trajectory. Also, a proper $G$ already proves compositeness before the jump.

### At the actual width

I took $E=2^{128}L$ with $L$ the odd part of $\operatorname{lcm}(1,\ldots,512)$. The [kernel](jump_divisor.cpp) follows two adjacent traces through the 734-bit $L$ and then takes 128 ordinary steps. It uses $V_{2i+1}=V_iV_{i+1}-w$ with the [weighted multiplication tensor](WEIGHTED.md#the-multiplication-tensor). The same coefficient bound works for a product of distinct inputs by Cauchy–Schwarz.

[The first run](results/jump_divisor.csv) returned **$G=1$** in 51.279 s of trace preparation and computation plus 17.997 s for the GCD. [A second field](results/jump_divisor_recheck.csv) gave the same GCD, low 64 bits and residue modulo 1,000,000,007 in 52.687 s plus 18.067 s. This cross-check compares the recorded summaries. The four smaller cases in the first file checked every pair update against GMP.

If any prime divisor had seen $x_j=2$ through $j=128$, its local root order would divide $2^{128}$ and therefore $E$. This rules out all those hits and several other orders. Any later first hit modulo an odd prime $q$ requires $q\equiv\pm1\bmod 2^{129}$. This statement concerns factors that cause a hit. It is **not** a trial-factor bound on the candidate.

## 2. An exact answer about the halfway tensor

The [native tensor](ENDPOINT.md#3-directly-on-the-transform-digits) has $D=2^{23}$ slots. Put $M=N+1$. Over a ring where $M$ is invertible its basis is $B_i T^i$ with $T^D=M^{-1}$. At $N$, this becomes the cyclic algebra $A=(\mathbb Z/N)[T]/(T^D-1)$. The centered seed is
$$
 Y=-83778+346030080T=a+bT,\qquad Y(1)=w.
$$
Let $C_j$ be multiplication by $F_j(Y)$ in $A$. These are the unnormalized tensor powers. Returning to carried digits at intermediate steps preserves the scalar at $T=1$ but can change other coordinates.

**Claim.** For $34074089\le j\le n-3$, $C_j$ is invertible over $\mathbb Z/N$. At $j=n-2$ it remains invertible if $N$ is composite and loses exactly one dimension if $N$ is prime. The only possible singular coordinate is $T=1$. In particular, the halfway answer can be read immediately without supplying $x_j$.

**Proof of the divisor restriction.** At any prime $q\mid N$, the $D$ roots $t$ of $T^D=1$ are distinct in a splitting field. Multiplication by a polynomial is diagonal there, with entries given by evaluation. Suppose $F_j(Y(t))=0$. A root $z$ with $z+z^{-1}=Y(t)$ has order exactly $2^{j+2}$. Let $f$ be the order of $q$ modulo $D$. Then $t\in\mathbb F_{q^f}$, so $z^{q^f}=z$ or $z^{-1}$ and $2^{j+2}\mid q^f\pm1$.

Set $h=\max(v_2(q-1),v_2(q+1))$. For $m\ge1$ repeated difference of squares gives $v_2(q^{2^m}-1)=h+m$ and $v_2(q^{2^m}+1)=1$. If $f=1$ we need $h\ge j+2$. Otherwise the first power of two $f=2^m$ giving 1 modulo $D$ has $m=\max(1,23-h)$, hence $h+m=\max(h+1,23)$. In the indicated interval we must have $h\ge j+1$. Thus $q\equiv\pm1\bmod 2^{j+1}$. The [minus-side divisor lemma](GENERATOR.md#minus-side-divisor-lemma) with $R=34074090$ rules out a proper divisor of this form. The exceptions are absent since $9\cdot2^n$ is neither a square nor a cube.

There is a shorter independent proof sufficient for the halfway claim. Take $s=45426616$, $d=2^s$. A proper factorization with one divisor $\pm1\bmod d$ has the form $(du+\epsilon)(dv-\epsilon)$ with $1\le u\le v$. Since $2s\le n$, expansion forces $v-u=dk$. If $k=0$ then $9\cdot2^n$ is a square. Otherwise $9\cdot 2^{n-2s}=uv+\epsilon k\ge 1+(d-1)k\ge d$, impossible because $3s-n=5$. This proves the exclusion for $j\ge s-1$ without using the earlier descent.

**Proof in the prime case.** Since $j+2\le n$, the order of $z$ divides $N+1$, so $Y(t)$ belongs to the base field. Frobenius sends $t$ to $t^{-1}$. As $b$ is a unit this forces $t=\pm1$. At 1 the seed only reaches zero at $n-2$. At $-1$ the trace is $-346113858$. Its discriminant has [Jacobi symbol](jump_study.py) $+1$, so for prime $N$ the corresponding roots belong to the base field and their orders divide $N-1$, which has only one factor of 2. This excludes a zero there.

[Small direct determinant checks](results/jump_rank.csv) covered 92,947 positions across 769 ladders. For 768 cases I used $D=4$, $Y(1)=w$, $Y(-1)=2$ and an elementary size cutoff. The other case uses the actual 16-slot representation at $n=343$ and directly checks the second branch. In the 25 prime cases adding the projector onto $T=1$ repaired the singular endpoint. All 744 composite endpoints were invertible.

## 3. Making all eight dimensions respond

The obstruction in the affine construction suggests **using an input fixed by inversion**. In $B=(\mathbb Z/N)[T]/(T^8-1)$ set
$$
 U=9+377(T+T^{-1}),\qquad Z=V_9(U),\qquad H=F_{n-2}(Z).
$$
Then multiplication by $H$ is the **zero matrix for a prime and an invertible matrix for a composite**. Here is how I chose 377.

If $N$ is prime, the eight roots $t$ have $t^N=t^{-1}$. The values of $t+t^{-1}$ are $2,-2,0,0,A,A,-A,-A$, where $A=3\cdot2^{(n+1)/2}$ and $A^2\equiv2\pmod N$. They all lie in the base field. For every distinct input $u$ the following pair of Jacobi symbols holds.

| $u$ | $(u+2\mid N)$ | $(u-2\mid N)$ |
|---|---:|---:|
| 9 | −1 | +1 |
| 763 | −1 | +1 |
| −745 | −1 | +1 |
| $9+377A$ | −1 | +1 |
| $9-377A$ | −1 | +1 |

The [coefficient search](symmetric_jump.py) uses only small numbers. For $x=|c+dA|$, $c=7,11$ and $\gcd(c,d)=1$, use $2d^2N\equiv c^2-2d^2\bmod x$. Quadratic reciprocity reduces the symbol to $x$ modulo $|c^2-2d^2|$ and the sign and residue modulo 8. The first positive $d$ coprime to 77 meeting all ten signs was 377. [Full-size GMP checks](results/jump_symbols.csv) confirmed them separately.

For a prime, the discriminant $u^2-4$ is nonsquare. A root $z+z^{-1}=u$ has $z^N=z^{-1}$. From $(1+z)^2=(u+2)z$ one gets $z^{(N+1)/2}=-1$. Thus $z^9$ has exact order $2^n$ and every $F_{n-2}(V_9(u))=0$. Distinct roots of $T^8-1$ give the zero element. Conversely the divisor argument in §2 with 23 replaced by 3 forces any prime divisor seeing even one zero to be $\pm1\bmod 2^{n-1}$. A proper divisor and its cofactor would each be at least $2^{n-1}-1$, too large. Therefore a composite gives an invertible matrix.

[All 18 direct trials](results/jump_symmetric.csv) used a separately selected coefficient at each exponent. Four primes gave the zero matrix and 14 composites gave invertible matrices. The eight channels represent five distinct trace inputs. They share a modulus and are not eight independent primality tests. One of them is still the original seed. The selection calculation alone gives no primality verdict.

## 4. Why fast auxiliary jumps miss the rank change

In either [certified transform field](results/weight_pair_fields.csv) of prime order $p$, a scalar $y$ is the trace of a nonzero root with order dividing $p-1$ or $p+1$. Thus use
$$
 F_j(y)=V_e(y),\qquad e=2^j\bmod ((p^2-1)/2).
$$
The [implementation](random_rung.cpp) computes this for all $D$ inputs $a+b\omega^i/\rho$, with $\rho^D=M$ and $\omega$ of order $D$. It collects the determinant, mean, zero count and [carry projection](ENDPOINT.md#4-three-steps-away-with-a-transposed-transform). No earlier rung or saved checkpoint is used.

| Rung | Field 1 | Field 2 |
|---:|---:|---:|
| 68,139,921 | 0.624 s | 0.609 s |
| 136,279,841 | 0.619 s | 0.604 s |

These [single timings](results/random_rung.csv) cover a pass over 8,388,608 channels per field including the reductions to summary values. They exclude field selection, table validation and the small common exponent calculation. At rung 128, direct field iteration agreed on all the recorded summaries. On two smaller widths the Python test separately replays every field channel through the endpoint.

**Why this cannot serve as a zero test.** For $j\ge23$, any auxiliary prime $p\ge5$ supporting a zero in the original uncarried tensor must have $p\equiv\pm1\bmod 2^{j+2-23}$. Indeed a root of $T^D=M^{-1}$ has field degree $f\le D$, and a zero implies $2^{j+2}\mid p^f\pm1$. Removing the odd part of $f$ preserves the two valuations and repeated squaring increases the larger one by at most 23. For a split field the stronger requirement is $p\equiv\pm1\bmod 2^{j+2}$. Thus even a genuine prime endpoint gives zero singular channels in the two 60-bit fields. The recorded values describe the uncarried tensor in those fields. They do not give the actual Lucas residue modulo $N$.

## 5. Did the search get cheaper?

On the [earlier 768 fixtures](results/jump_local.csv), the Lucas screen with $E=\operatorname{lcm}(1,\ldots,128)$ found 588 proper divisors, including 16 in the 167 cases that survived trial division through 10,000. A base-3 P−1 test with the same exponent found 13 of those 167. Eight Lucas hits in that subset were additional.

For a fresh comparison I took the first 512 survivors of trial division through 10,000 in $k=9+462i$, $N=k2^{4093}-1$. The [measurements](results/jump_screen.csv) and [extra controls](results/jump_compare.csv) include the GCD, with the Lucas seed built inside its timer. The jump queries after finding a divisor are excluded. The Lucas trace starts at $V_k(9)$, so the effective index on 9 is $kE$.

| Python screen | Proper factors | Seconds |
|---|---:|---:|
| Base 3, P−1 at $E$ | 45 | 2.443 |
| Base 3, P−1 at $kE$ | 49 | 2.628 |
| Lucas at $kE$ | 42 | 5.725 |
| Base 3, P−1 at $\operatorname{lcm}(1,\ldots,300)$ | 77 | 5.815 |

The Lucas screen found eight cases absent from all three controls. Running it after the first control on 467 survivors cost 5.224 seconds for 15 more hits. Their [full ordinary tests](results/jump_avoided.csv) took only 1.729 seconds combined. This particular extra screen loses time. These single local comparisons do not estimate a record-width speedup.

**Next mathematical target.** Find a cheap way to evaluate one coefficient of the symmetric endpoint in the candidate ring. Any nonzero coefficient proves compositeness. A zero coefficient alone proves nothing. Recovering it by following five traces would cost more than the ordinary first test.

## Reproduction

Run from the project directory on macOS with GMP. The full-width divisor checks each take roughly a minute here. The programs below write experimental C++ runs into the build directory. The Python studies refresh their result CSVs.

```sh
sh tools/build_cpu.sh
build/random_rung results/weight_pair_fields.csv > build/random_rung.csv
build/jump_divisor results/weight_fields.csv > build/jump_divisor.csv
build/jump_divisor results/weight_compact_fields.csv > build/jump_recheck.csv
build/jump_control
build/jump_symbols
python3 jump_study.py
python3 symmetric_jump.py
python3 jump_screen.py
python3 -m unittest -q
```
