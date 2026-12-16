# A shorter check of a Mersenne witness

**For prime exponents $p\ge13$ put $M=2^p-1$ and $h=\lfloor3p/11\rfloor+1$.** I derived the following criterion. It is an elementary argument, with no claim about priority.

Take any integer $T$ and apply $f(t)=t^2-2\pmod M$ exactly $h-2$ times. **If the result is zero, $M$ is prime.** The verifier does not require evidence about the origin of $T$. A failed witness by itself says nothing about primality. A prime always has such a witness.

For $M=2^{107}-1$, the residue

$$
T=127323762311616017529673676600762
$$

passes after 28 squarings. Starting at 4 and doing 77 squarings produces this particular $T$. That generator plus the check takes the usual 105 squarings in total. The saving applies when somebody else has already supplied the witness.

## Why the previous speed comparison does not settle the tensor question

[The previous product](FOLDED_PRODUCT.md) used a long list of possible factor indices and packed them into a rectangle. Its side length grows exponentially. Instead, put the powers of a single element on the axes of a binary tensor. Make one endpoint condition force the behavior of every entry.

Over the integers modulo $M$, work with pairs representing $a+bu$ with the multiplication rule $u^2=Tu-1$. Thus $u^{-1}=T-u$. For each bit string of length $h$, form

$$
A_{e_0,\ldots,e_{h-1}}=\prod_{j=0}^{h-1}\left(u^{2^j}\right)^{e_j},\qquad e_j\in\{0,1\}.
$$

This is a product of two-entry lists over the quadratic ring. It contains the powers $u^0,\ldots,u^{2^h-1}$. Set $s_i=u^{2^i}+u^{-2^i}$. Then $s_0=T$ and $s_{i+1}=s_i^2-2$. The test $s_{h-2}=0$ implies $u^{2^{h-1}}=-1$ by multiplying by $u^{2^{h-2}}$. Write $H=2^h$.

Modulo **every** prime divisor $q$ of $M$, $u^H=1$ and $u^{H/2}=-1\ne1$. The order is exactly $H$ because $H$ is a power of two. Thus all $H$ tensor entries stay distinct modulo every such $q$. We never need to enumerate them. With $h=p$ and $T=4$ this is the Lucas–Lehmer trace recurrence. In that case a prime factor $q\le\sqrt M$ cannot accommodate $2^p$ distinct entries in a ring of only $q^2$ elements.

Shortening the tensor requires more than the count of entries. The following arithmetic restriction is what permits the shorter check.

## Every prime factor must equal 1 or −1 modulo H

In the pair ring modulo $q$, let $v=2u-T$, so $v^2=T^2-4=\Delta$. If $\Delta=0$ modulo $q$, substituting $u=T/2=\pm1$ into the relation would give $1=-1$ at the halfway power. This is impossible since $q$ is odd.

Otherwise $v^q=\Delta^{(q-1)/2}v=\pm v$, since multiplication by the nonzero $\Delta$ permutes nonzero residues and hence $\Delta^{q-1}=1$. The binomial expansion modulo $q$ gives $u^q=(T\pm v)/2$. These two choices are $u$ and $u^{-1}$. Consequently $H\mid q-1$ or $H\mid q+1$.

## The shorter bound

Here is the key integer argument. A divisor in either congruence class would force two successive integer equalities that cannot both hold.

Put $d=2^{p-3h}$, so $M=dH^3-1$. We have $3h\le p$ for $p\ge13$, since $3h\le(9p+30)/11$ for $p\ge15$, and $p=13$ works directly. Also $11h>3p$, so $2d^3\le H^2$ by integrality of the exponents. Since $4h-p>h/3$, $h\ge4$ and $4h-p$ is odd, we have $4h-p\ge3$, hence $d\le H/8$. In particular $d$ divides $H$.

Assume there is a prime factor $q\le\sqrt M$. Write the two factors as

$$
q=aH+s,\qquad M/q=bH-s,\qquad s\in\{-1,1\}.
$$

The sign on the second factor follows from $M\equiv-1\pmod H$. Here $b\ge a\ge1$, and equality would give $2^p=(aH)^2$, impossible for odd $p$. Multiplying out gives

$$
dH^2=abH+s(b-a).
$$

Thus $b=a+tH$ for some positive integer $t$, and

$$
dH=a^2+t(aH+s),\qquad k=d-at=\frac{a^2+st}{H}.
$$

**First constraint.** Since $t(H-1)<dH$ and $d<H-1$, $t\le d$. Hence $a^2+st>-H$ and the integer $k$ is nonnegative. If $k=0$, then $s=-1$, $t=a^2$ and $d=a^3$. But $p-3h$ is not divisible by three because $p$ is prime and exceeds 3. Thus $k\ge1$.

It follows that $at\le d-1$, $a^2\ge H-d$ and

$$
 k\le\frac{(d-1)^2+d}{H}\le\frac{d^2}{H},\qquad
 t<\frac{d}{\sqrt{H-d}}.
$$

**Second constraint.** Multiply $a^2+st=kH$ by $t^2$ and use $at=d-k$ to obtain

$$
(d-k)^2+st^3=kHt^2.
$$

Since $d\mid H$, this gives $d\mid k^2+st^3$. Yet $k^2\le d^4/H^2\le d/2$ and $t^3<d/2$. The latter follows by squaring the desired bound and using

$$
4d^4\le2dH^2\le H^3/4<(H-d)^3.
$$

Thus $|k^2+st^3|<d$ and the only possible multiple is zero. This forces $s=-1$, $k=c^3$, $t=c^2$ for a positive integer $c$, by comparing prime exponents in $k^2=t^3$.

Now $d=c^2(a+c)$ and $(a-c)(a+c)=c^3H$. Therefore $c$, $a+c$ and $a-c$ are all positive powers of two, allowing 1. Their difference $(a+c)-(a-c)=2c$ is also a power of two. Two distinct powers of two with a power-of-two difference must be consecutive powers, so $a+c=2(a-c)$ and $a=3c$. Substitution gives $8c^2=c^3H$, impossible since $H\ge16$. This eliminates every possible small prime factor and proves the criterion.

## Existence and the cost of making a witness

For completeness, suppose $M$ is prime. Work with $y^2=3$ and $g=2+y=(1+y)^2/2$. Here $M\equiv7\pmod{12}$. Multiplying $1,\ldots,(M-1)/2$ by 3 and taking signed representatives permutes the absolute values. There are $\lfloor M/3\rfloor-\lfloor M/6\rfloor$ negative representatives, an odd count. Comparing products gives $3^{(M-1)/2}=-1$ modulo $M$, hence $y^M=-y$. Also 2 is a square modulo $M$ since $(2^{(p+1)/2})^2\equiv2$. Therefore

$$
g^{(M+1)/2}=\frac{(1+y)^{M+1}}{2^{(M+1)/2}}=\frac{1-3}{2}=-1.
$$

So $g$ has order $2^p$ and $g+g^{-1}=4$. The trace of $g^{2^{p-h}}$ is a valid witness. The [generator](short_trace.py) obtains it by iterating from 4.

Exactly $2^{h-2}$ residues pass for a prime. The odd powers of $g^{2^{p-h}}$ give $2^{h-1}$ primitive elements. Inverse pairs have the same trace, with no other duplications because the trace determines the two roots of $X^2-TX+1$ over a field. These traces are base-field elements because conjugation sends $g$ to its inverse. They exhaust the roots of the monic degree-$2^{h-2}$ polynomial $f^{\circ(h-2)}$. At $p=107$, uniform guessing therefore succeeds with probability about $2^{-79}$ per attempt.

The outstanding question is how to construct a trace of this order without already doing the first $p-h$ squarings. The tensor encodes the desired simultaneous property. The arithmetic argument shortens verification. Neither observation currently shortens end-to-end generation.

## Checks

* The [small audit](results/short_trace.csv) covered all 23 prime exponents from 13 through 107. It checked 56,350,676 possible divisors in the two residue classes by direct integer division and found none. It also expanded the actual tensor through $h=17$. Mere distinctness modulo the whole candidate can occur on composites and is insufficient.
* The [boundary audit](results/short_trace_boundary.csv) checked all 8,388,607 traces for the composite $2^{23}-1$. No trace passed. For $2047=23\cdot89$, depth 3 wrongly accepts four traces including 64, since $64^2-2=2\cdot2047$. Depth 4 accepts none. Here $11h=3p$ at depth 3, illustrating why the strict inequality in the proof matters. The public checker restricts inputs to $p\ge13$.
* At the illustrative exponent 136,279,841, the witness costs 99,112,611 prefix steps by this generator. Verification takes 37,167,228 more. Together they give the original 136,279,839 steps. These are operation counts, not a wall-clock benchmark.

Run from the repository root with standard Python.

```sh
python3 short_trace.py 107 127323762311616017529673676600762
python3 short_trace.py 107
python3 short_trace_study.py
python3 -m unittest -q test_short_trace
```

This is a mathematical derivation with computational checks. It has not been formally verified or independently reviewed.
