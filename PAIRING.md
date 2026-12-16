# Generating ten order witnesses with one Weil pairing

[Producer](pairing_witness.py) · [One-coordinate checker](pairing_check.py) · [Experiments](pairing_study.py) · [Shared-base comparison](pairing_compare.py) · [Tests](test_pairing_witness.py)

**Result.** On all 46 earlier prime controls we generated the required [159 scalar witnesses](results/pairing_workers.csv) from one small seed per prime. For each of the six ten-part examples a single pairing supplied every part. The ordinary modular order checker accepted the results without relying on any curve calculation. A separate proof lets us check just one coordinate without evaluating the pairing.

The construction gives an alternative way to generate the witnesses. It was slower in Python than sharing a base in the ordinary test. For the 41,149,829-digit number, we computed seed conditions only. Its [factor is now known](TENSOR_JOIN.md).

## 1. The construction

Use the [split family](SPLIT_ORDERS.md) $N=x^{4h}+1$, $x$ even, $h\ge3$. Write
$$
 T=x^h,\quad m=T^2,\quad c=\operatorname{rad}(x),\quad
 F=cT=\prod_{p\mid c}p^{e_p},\quad i=m\bmod N.
$$
Here $i^2=-1$ and $F\mid m$. For positive integer $a\ge2$ take
$$
 d=a^3-a,\quad E_d:\ Y^2=X^3-d^2X,\quad
 S=(da,d^2),\qquad J(X,Y)=(-X,iY).
$$
The point is on the curve over the integers since $(da)^3-d^2(da)=d^4$. Check $\gcd(2d,N)=1$. The map $J$ squares to negation. For a joint attempt we search using Jacobi symbols $(d/N)=1$ and $(a/N)=-1$. The first suffices for an odd-only attempt.

For a prime $N$, the first symbol makes $d^2$ a fourth power. The [curve point count in Tsumura, Theorem 2.1](https://arxiv.org/pdf/0912.2116#page=2) applies to $N=1^2+m^2$ with $4\mid m$. It gives $\#E_d(\mathbb F_N)=N-1=m^2$ and trace 2. Frobenius $\pi$ satisfies $(\pi-1)^2=[-m^2]$. It commutes with $J$ since $i$ is in the field. Hence $(\pi-1-[m]J)(\pi-1+[m]J)=0$. Nonzero elliptic curve endomorphisms are isogenies, so one factor vanishes. Thus $\ker(\pi-1)=E_d[m]$, a group isomorphic to $(\mathbb Z/m)^2$.

**The bilinear operation.** Project once to $P=[m/F]S$. Both $P$ and $JP$ are $F$-torsion. The [Weil pairing](https://ocw.mit.edu/courses/18-783-elliptic-curves-fall-2025/mit18_783_f25_lec23.pdf#page=10) is alternating, bilinear and nondegenerate. It factors through the exterior square of this rank-two module. In a basis, applying it to $P$ and $JP$ raises a primitive root of unity to their coordinate determinant. This is the tensor operation here. The argument uses conventional elliptic curve theory, with no assumption about recent conjectural work or priority.

Compute
$$
 W=e_F(P,JP),\qquad w_p=W^{F/p^{e_p}}\bmod N.
$$
If $P,JP$ span $E[F]$, then $W$ has order $F$ and each $w_p$ has exactly the required order $p^{e_p}$. For just one worker, set $r=p^{e_p}$ and take $e_r([m/r]S,J[m/r]S)$. Compatibility of the pairing gives the same $w_p$. Both routes agreed in all 159 cases. These formulas are conditional on primality for generation. For acceptance we require the unconditional [split-order tests](split_orders.py) on the residues, or the point check below. An unsuccessful seed alone gives no verdict.

**Why the second symbol helps.** The $X$-coordinate of $(1+J)R$ for a point with nonzero $X$ is $-iY^2/(2X^2)$, a square since $-i/2=((1-i)/2)^2$. Thus the nonsquare $da$ keeps $S$ outside the image of $1+J$. The image has index two, since the kernel consists of the origin and $(0,0)$. Under $[m/2]$ it maps into $\{O,(0,0)\}$, which has index two in $E[2]$. By surjectivity onto $E[2]$ the image is the entire preimage of that pair. Thus $[m/2]S$ is one of $(\pm d,0)$, and $J$ interchanges those two. This guarantees the 2-component if $N$ is prime. The odd components can still fail.

**One Miller loop.** For normalized Miller functions and independent points, the [standard formula](https://ocw.mit.edu/courses/18-783-elliptic-curves-fall-2025/mit18_783_f25_lec_s_23.pdf#page=21) gives $e_r(P,Q)=(-1)^r f_{r,P}(Q)/f_{r,Q}(P)$. With $Q=JP$ and local coordinate $t=-X/Y$, we have $t\circ J=i t$. The pole of order $r$ at the identity then gives $f_{r,Q}(P)=i^{-r}f_{r,P}(-Q)$. So we compute
$$
 e_r(P,JP)=(-i)^r f_{r,P}(Q)/f_{r,P}(-Q).
$$
Vertical denominators cancel. Each line $UX+VY+L$ contributes the ratio $(UX_Q+L+VY_Q)/(UX_Q+L-VY_Q)$. The implementation uses Jacobian coordinates and accumulates both products. The tests separately use two affine Miller loops with their vertical denominators on the prime controls below 301 bits.

## 2. A primality certificate using one coordinate

This argument bypasses the pairing and the earlier fourth-power divisor lemma. For a projected input $u=X(P)/d$ let $k=T$ and $L=ck=F$. For an unprojected input $u=a$ let $k=m/c$ and $L=ck=m$. Given just $u$, require $\gcd(u^3-u,N)=1$. Over each prime $q\mid N$, one may choose the twist with $d'=u^3-u$ and use $R=(d'u,d'^2)$. Its normalized coordinate is $u$. Everything below depends only on that coordinate. 

Compute $B=[k]R$. For each $p\mid c$ set $U_p=[c/p]B$ and require that $U_p$ be finite, with nonzero normalized coordinate, and $[p]U_p=O$. Also require that $U_p,JU_p$ be linearly independent over $\mathbb F_p$.

* For $p=2$ the nonzero coordinate already excludes $(0,0)$, the only nonidentity fixed 2-torsion point of $J$.
* For $p\equiv3\bmod4$ dependence would give an eigenvalue squaring to $-1$ modulo $p$, which is impossible.
* For $p\equiv1\bmod4$ pick $b^2=-1\bmod p$. Require the normalized coordinate of $[b]U_p$ to differ from the negative of that of $U_p$. This rules out both signs at once.

Over every $q\mid N$ these conditions imply $[L]R=O$ and give an independent pair after multiplication by $L/p$ for each $p\mid L$. Therefore $R,JR$ generate a subgroup of order $L^2$. Indeed the kernel of the map from $(\mathbb Z/L)^2$ would otherwise contain an element of prime order $p$, contradicting the checked independence.

If $N$ were composite it would have a prime factor $q\le\sqrt N$, hence $q\le T^2$. The curve has at most $2q+1\le 2T^2+1$ rational points, from at most two ordinates per abscissa and the identity. But $L^2\ge4T^2$, a contradiction. This check uses no assumption about the candidate being prime.

**Reduction safety.** The checker uses homogeneous coordinates $(X:Z)$ on the normalized line. Doubling sends them to $((X^2+Z^2)^2:4XZ(X^2-Z^2))$. Differential addition of $(X:Z),(U:V)$ with difference $(a:b)$ gives $(b(XU+ZV)^2:a(XV-ZU)^2)$. The input difference must be finite and nonzero modulo every prime divisor. These identities follow by the chord rule and remain valid at infinity by substitution. A differential addition with zero in both outputs over a field would force the difference to have zero or infinite abscissa. The checker uses unit tests for finite nonzero values, requires zero denominator and unit numerator at infinity and checks inequality by a unit cross-product. Hence all checks survive reduction at each prime divisor. The full-coordinate producer is untrusted and is never used to certify those reductions.

## 3. Controls and one failed shortcut

The [512 previous controls](results/pairing_controls.csv) were run through up to 12 filtered seeds each. Of 46 primes, 35 passed on the first seed, eight on the second, one on the third and two on the fifth. None of 466 composites supplied a passing certificate. All [46 projected points](results/pairing_certificates.csv) and the corresponding original seeds passed the separate coordinate checker.

The [fresh 3-only experiment](results/pairing_three.csv) uses every multiple of 6 between 516 and 1,539 for $h=4,8,16$. Each case tries at most three seeds with $(d/N)=1$ starting at $a=2$. Full order coverage of $N-1$ or a Fermat failure establishes the reference independently. All 18 primes gave a valid 3-component, 15 on the first attempt and three on the third. No success was observed among the 495 composites. A single component passing does not establish primality in general.

**Avoid a duplicate.** The second seed 3 cannot rescue a failed seed 2 on a prime in this experiment. The curves with $d=6,24$ are identified by $(X,Y)\mapsto(4X,8Y)$. On the first curve the second seed pulls back to $(18,72)=-((12,36)+(6,0))$. The cofactor $m/3^{e_3}$ is even, so projection kills the 2-torsion difference. Simultaneous negation of both pairing arguments leaves the answer unchanged. The original rows retain the redundant attempt for reproducibility.

## 4. Cost and the large seed

For the 41,149,829-digit example $x=6\,469\,693\,230$, $h=2^{20}$, $c=x$. The first [filtered joint seed](results/pairing_record.csv) is $a=82$, $d=551286$, $S=(45205452,303916253796)$. The two Jacobi symbols use only tiny residues. If $u$ is the odd part of the symbol numerator, quadratic reciprocity reduces the symbol to $(N\bmod u\,/\,u)$ since $N\equiv1\bmod8$. This finds a starting point without running a large ladder.

| Step on that example | Scalar bits |
|---|---:|
| Project $S$ using $m/F=x^{h-1}$ | 34,174,161 |
| Pairing index $F=x^{h+1}$ | 34,174,226 |
| Check the projected coordinate using $T=x^h$ | 34,174,194 |
| Check a raw seed using $m/c=x^{2h-1}$ | 68,348,354 |

These are bit lengths of scalars. A curve step takes several modular operations. No record-width scalar multiplication or pairing was performed. A [later experiment](TENSOR_JOIN.md) proved this candidate composite.

The largest ten-part control has 1,313 bits. These Python medians use preselected successful inputs, excluding seed searches and retries. The [first run](results/pairing_times.csv) used seven repetitions and [the shared-base comparison](results/pairing_compare.csv) used eight, rotating method order within each run.

| Task | Median milliseconds |
|---|---:|
| Generate just the 3-component by ordinary powering | 3.831 |
| Generate just the 3-component by pairing | 28.541 |
| Generate ten scalars by ten powers | 37.783 |
| Generate ten scalars by one pairing and extraction | 55.971 |
| Generate ten scalars from one conventional common base | 14.452 |
| Generate one projected coordinate | 9.353 |
| Verify an already supplied projected coordinate, comparison run | 24.201 |
| Check one raw elliptic seed, comparison run | 32.037 |
| Check one ordinary common base by Lucas, comparison run | 5.236 |

Generation rows exclude subsequent validation. The common-base control computes $t=b^{(N-1)/c}$ once and checks $t^c=1$ and $\gcd(t^{c/p}-1,N)=1$ for every $p\mid c$. This is the relevant inexpensive baseline here. The pairings demonstrate a construction and the single-coordinate proof permits a separate verifier. Neither shows a speed advantage for discovery.

## Reproduction

For a quick check use [the demo](pairing_demo.py). Its 3-only mode omits the duplicate seed 3. Replaying the fresh batch with at most two distinct attempts recovered all 18 successful witnesses unchanged. The other 495 cases gave no witness.

~~~
python3 pairing_demo.py
python3 pairing_demo.py 2232044164350 8
python3 pairing_demo.py 834 4 --three
python3 pairing_demo.py --record-seed
~~~

Run the following commands from the workspace. The study scripts rewrite their corresponding CSVs, including timings.

~~~
python3 pairing_study.py
python3 pairing_compare.py
python3 -m unittest -q test_pairing_witness
~~~

