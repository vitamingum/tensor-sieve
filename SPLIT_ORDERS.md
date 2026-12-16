# Ten independent parts of a primality certificate

[Python experiment](split_orders.py) · [Independent checks](test_split_orders.py) · [Operation counts](results/split_work.csv)

**The idea is to split the proof by coprime orders.** Ten workers can check ten separate witnesses without agreeing on intermediate residues of a common sequence. This solves an independence problem for verification. Finding the ten witnesses cheaply remains open.

For the earlier base $49\cdot2^{27}$ there are two parts, one each for 2 and 7. To try ten, take
$$
 x=2\cdot3\cdot5\cdot7\cdot11\cdot13\cdot17\cdot19\cdot23\cdot29=6\,469\,693\,230,
 \quad h=2^{20},\qquad N=x^{4h}+1 .
$$
This is a 41,149,829-digit number. The [progression sieve](gfn_audit.py) tested the 142,214 possible prime factors through $2^{44}$ and found none. Every prime divisor must be 1 modulo $8h$ because $x$ has order $8h$ modulo that divisor. A [deeper sieve](TENSOR_JOIN.md) found the factor 247,274,277,961,729.

## What a worker checks

Take even $x\ge2$, $h\ge3$, $T=x^h$ and $c=\operatorname{rad}(x)$, the product of distinct primes dividing $x$. Exclude cubes $T$. Set $F=cT$ and write $F=\prod_p p^{e_p}$, so $e_p=h v_p(x)+1$. The worker for $p$ receives $w_p$ and computes
$$
 v_p^*=w_p^{p^{e_p-1}}\bmod N,\qquad
 1+v_p^*+\cdots+(v_p^*)^{p-1}\stackrel{?}{=}0\bmod N .
$$
Use a geometric sum to avoid dividing by a possible zero divisor. For any prime $q\mid N$, $q\ne p$. A pass implies $v_p^*\ne1$ and $(v_p^*)^p=1$ in $\mathbb F_q$, hence $w_p$ has exact order $p^{e_p}$ there. If all workers pass, every such $q$ is 1 modulo $F$. The lemma below makes this a primality proof. A failed check of arbitrary inputs gives no verdict. Conversely if $N$ is prime, the cyclic group of order $N-1$ supplies these witnesses because $F\mid N-1$.

The familiar separate order checks are related to [Pocklington's criterion](https://t5k.org/prove/prove3_1.html). The specific extra step here is a divisor exclusion at $F=c(N-1)^{1/4}$ for this family. I have not established priority for it. The proof adapts the [earlier descent](QUARTER.md) to a smooth fourth power.

**Where the tensor enters.** For $R=\mathbb Z/N$ the group algebra of the cyclic group of order $F$ factors as
$$
 R[C_F]\cong \bigotimes_{p\mid c} R[C_{p^{e_p}}].
$$
This follows by matching the natural bases under the Chinese remainder isomorphism of the groups, with the tensor product taken over $R$. Each witness specifies an evaluation on one factor. In every prime field below $R$, the product of the evaluations on the generators has exact order $F$ because the component orders are coprime. There is no need to expand the tensor. The speed estimate is from parallel verification, with no assumption of faster arithmetic from the tensor notation.

## Divisor exclusion

Let $T>1$ be even, $c=\operatorname{rad}(T)$ and $c^3\mid T$. Then $T^4+1$ has a nontrivial proper divisor congruent to 1 modulo $cT$ **if and only if $T$ is a cube**.

Suppose such a divisor exists. Its cofactor is also 1 modulo $cT$, giving
$$
 T^4+1=(1+cTu)(1+cTv),\qquad 1\le u\le v .
$$
Expanding and using $c^3\mid T$ gives $u+v=cTw$ and $uv+w=(T/c)^2$ for a positive integer $w$. Thus $a=T/c>b=u>0$ satisfies
$$
 a^2+b^2-Cab=w,\qquad C=c^2w\ge4 .
$$
Replace $(a,b)$ by $(b,Cb-a)$. The equation is invariant. Since $a/b+b/a>C$, the new second entry is strictly smaller than $b$. It cannot be negative, because then the invariant is at least $C>w$. Positive integer descent therefore ends at $(s,0)$ with $w=s^2$.

Recover the starting pair by reversing the recurrence. Write $U_0=1$, $U_1=C$ and $U_{j+1}=CU_j-U_{j-1}$. Then $T/c=sU_j$ for some $j\ge1$ with $C=c^2s^2$. In particular every prime of $U_j$ must divide $c$. We show this is impossible for $j\ge2$.

* For even $j\ge2$, $U_j>1$ and $U_j\equiv\pm1\bmod C$.
* For $j=2m+1\ge3$, the recurrence gives $U_{2m+1}=U_m(U_{m+1}-U_{m-1})$. For example this follows by induction from $U_{r+s}=U_r U_s-U_{r-1}U_{s-1}$ for positive indices. If $m$ is even, $U_m$ is excluded as above. If $m$ is odd then $U_{m+1}-U_{m-1}>2$ and is $\pm2\bmod C$. As $4\mid C$, this difference has exactly one factor of 2 and no odd prime divisor of $c$. It must have a prime divisor outside $c$.

Thus $j=1$, so $T/c=sC=c^2s^3$ and $T=(cs)^3$. Conversely for $T=r^3$, $r$ is divisible by $c$ and $1+r^4=1+rT$ is a proper divisor of $1+r^{12}$ of the required form.

## Cost and the remaining problem

For the ten-prime example each $e_p=h+1$. The largest exponent to check is $29^h$ with 5,093,963 bits. A 10-bit fixed window needs at most 1,022 table products, one square per bit and one product per window. The geometric sum takes at most $p-2$ additional multiplications. The 2-part uses just $h$ squarings. Thus the longest check takes **at most 5,604,409 modular products** and all ten take at most 37,496,070 together. For the earlier base $49\cdot2^{27}$ the largest bound is 28,311,552. The model counts squares and general multiplications equally and omits additions, memory traffic, hardware contention and setup outside these powers. These are arithmetic bounds for supplied certificates, not measured end-to-end gains.

In contrast the ordinary generator takes $w_p=g_p^{(N-1)/p^{e_p}}$ for suitable bases $g_p$. The shortest of those exponents, for $p=29$, still has 131,602,805 bits. In a multiplication-only circuit on one arbitrary generator, depth $d$ reaches exponents of magnitude at most $2^d$. For a generator of order $N-1$, even the smallest possible positive exponent giving order $p^{e_p}$ is $(N-1)/p^{e_p}$. Dividing this one exponentiation into ten independent copies does not help. Using $x$ alone also fails because its order is only $8h$.

**Next experiment.** Target the odd part $p=3$ first. A useful construction would produce a point of exact order $3^{h+1}$ from the public parameters using much less work than conventional exponentiation. A cheap cube root of unity would handle only the bottom level. One can already exclude a particular small formula for that level.

Let $D=4h$ be a power of two and let $A,B$ have integer coefficients and degree below $D$, with $B(x)$ a unit modulo $N$. A cube-root target $v=A(x)/B(x)$ satisfying $1+v+v^2=0$ must obey
$$
 \sum_i(a_i^2+a_i b_i+b_i^2)>x .
$$
Indeed for a primitive $2D$th root $\zeta$ and primitive cube root $\omega$, the element $A(\zeta)-\omega B(\zeta)$ is nonzero since the cyclotomic fields of coprime conductors here have compositum of degree $2D$. Its relative norm $A^2+AB+B^2$ at $\zeta$ vanishes under evaluation at $x$ modulo $N$, so the absolute norm is divisible by $N$. By AM–GM on the squared magnitudes of all $2D$ conjugates and orthogonality over the odd powers of $\zeta$, the displayed sum is at least $N^{1/D}>x$. For $B=1$ even coefficients of magnitude 39 at every position would give at most 6,379,536,424, below $x$. Larger coefficients or different coordinates remain possible.

## Checks

* [512 controls](results/split_controls.csv) compare the certificate with full factor coverage of $N-1$ or a direct Fermat failure. There were 46 primes and 466 composites. This includes a sweep over 504 small cases and eight selected ten-part controls, six positive and two negative. The positives were selected to exercise the code and give no estimate of prime density.
* [159 supplied witnesses](results/split_proofs.csv) cover the 46 primes. The tests check their generating bases, exact orders and rejection after removing an input or replacing it by 1.
* [Divisor scans](results/split_divisors.csv) tested 3,071,938 possible divisors for 114 values of $T$, with hits precisely on the 19 cube cases.

Run `python3 split_orders.py` and `python3 -m unittest -q test_split_orders` from the workspace. The Python verifier is a small-scale reference implementation, and its checks are run serially. No large witness was generated.

