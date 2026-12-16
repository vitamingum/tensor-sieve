# Why the second square root needs larger coefficients

[Main criterion](RECIPROCITY.md) · [Minimum search](lift_bound.py) · [1,988 measurements](results/lift_energy.csv)

Write $D\ge4$ for a power of two, $x=2y^2$ for an even integer $y\ge2$, $N=x^D+1$, and $R=\mathbb Z[Z]/(Z^D+1)$. Represent each element by its unique polynomial of degree below $D$. Let $C(P)$ be the sum of the squares of its coefficients and let the bar send $Z$ to $Z^{-1}$.

For any integer $d$ put
$$
 T=y Z^d(Z^{D/4}+Z^{-D/4}).
$$

The [first lift](RECIPROCITY.md) attains the minimum $C(T)=x$ among polynomials whose squares give $x^{2d+1}$ modulo $N$. **If $P(x)^2=\pm T(x)\pmod N$, then $C(P)>x$.** This holds regardless of primality. It addresses polynomials with integer coefficients in this specific basis. It gives no lower bound on the cost of a circuit that uses other representations, or even one that generates very large coefficients cheaply.

## Proof

Absorb the sign into $T$ and suppose $E=C(P)\le x$. Evaluation at $x$ has kernel $(x-Z)$ in $R$, so
$$
 P^2=T+(x-Z)H,\qquad H\in R .
$$
Indices below run modulo $D$ for supports and magnitudes. Shifting through the boundary changes signs. The two nonzero coefficients of $T$ are of magnitude $y$, separated by $D/2$.

**The carry vector is small.** Every coefficient $b_j$ of $P^2$ is the scalar product of the coefficients of $P$ and $Z^j\bar P$. Thus $|b_j|\le E$ and
$$
 |b_j|^2+|b_{j+D/2}|^2\le E^2.
$$
Indeed multiplication by $Z^{D/2}$ is an orthogonal map with square $-I$, so the two test vectors are orthogonal. Also $(x-1)\|H\|_\infty\le E+y<2(x-1)$. Every coefficient of $H$ is 0 or $\pm1$. Modulo 2, $P^2$ has only even indices and both $x$ and $y$ are even. Hence $H$ has only odd indices.

At most one of the two target positions can support $H$. If both did, both corresponding $|b_j|$ would be at least $x-y$, impossible since $2(x-y)^2>x^2$ for $y\ge2$.

**There is no carry outside those positions.** At such a position $j$ a nonzero carry forces $|b_j|=x$ since $j$ is odd and the preceding carry is zero. Then $E=x$ and equality in Cauchy–Schwarz gives $P=\pm Z^j\bar P$. Thus $P^2=Z^{2j}\overline{P^2}$. Two distinct outside positions cannot both give this equality, since $Z$ has order $2D$ and $R$ is a domain.

Evaluation at 1 modulo 2 shows that the number of nonzero carries has parity $E$. In this case $E=x$ is even. There must be exactly one additional carry, at a target position. The odd coefficients of $P^2$ now have three distinct nonzero magnitudes $x,x-y,y$. The middle magnitude follows from $|b_i|\le x$. Reflection $i\mapsto 2j-i$ modulo $D$ preserves magnitudes and parity. It would have to fix all three positions but can fix only two. This excludes every outside carry.

**A single carry at a target position is impossible.** Identify $Z$ with $\zeta$, a primitive $2D$th root, and $i=\zeta^{D/2}$. For a lone carry $h=\pm1$ at position $j$, we have
$$
 P(\zeta)^2=\zeta^j(A+Bi-h\zeta),\qquad A=h x\pm y,\quad B=\pm y .
$$
Here $|A|>|B|>0$. Put $e=D/2$, $W=(A+Bi)^e$ and $L=(A^2+B^2)^{e/2}=|W|$. The norm down to $\mathbb Q(i)$ of the parenthesis is $W-i$ because the minimal polynomial of $\zeta$ over $\mathbb Q(i)$ is $U^e-i$ and $e$ is even. The absolute norm of the entire right side is therefore
$$
 L^2+1-2\,\mathrm{Im}(W).
$$
We have $|\mathrm{Im}(W)|<L$. Otherwise $W$ is purely imaginary, so $((A+Bi)/(A-Bi))^e=-1$. The ratio would be a root of unity in $\mathbb Q(i)$, yet none of $1,-1,i,-i$ is possible for $|A|>|B|>0$. Integrality now places the norm strictly between $(L-1)^2$ and $(L+1)^2$, and its difference from $L^2$ is odd. This contradicts its being the norm of a square.

**No carries is impossible too.** If $P^2=T$ in $R$, then $P^4=x Z^{2d}$. After adjoining more roots of unity, a cyclotomic field would contain the positive real fourth root of $x$. Its field over $\mathbb Q$ contains $\sqrt2$ and has degree four, since $y\sqrt2$ has negative quadratic norm and cannot be a square in $\mathbb Q(\sqrt2)$. This real field misses the imaginary conjugates and is not Galois. Every subfield of an abelian Galois extension is Galois. This final contradiction proves the bound.

## Exact minima for known residues

For an already computed residue $r$ we can minimize $C(P)$ without enumerating all polynomials. Vary a minimizing vector by $\pm(x-Z)Z^j$. Both directions have nonnegative cost difference, giving $|x p_j\mp p_{j+1}|\le(x^2+1)/2$ with the wrap sign chosen appropriately. Thus
$$
 \max|p_j|\le \left\lfloor\frac{x^2+1}{2(x-1)}\right\rfloor=x/2
$$
for even $x\ge4$. Consequently the integer $P(x)$ has magnitude below $N$ and must be $r$ or $r-N$ when $0\le r<N$. Divide each by $x$ with a balanced remainder and branch at ties $\pm x/2$. Keep the cheapest path to each quotient and require zero quotient after $D$ digits.

On the 12 prime inputs of the [lift controls](results/cyclotomic_lift.csv), [the profiles](results/lift_energy.csv) include every $k=m,\ldots,sD$ for the residue $3^{(N-1)/2^k}$. All 12 give cost 1, then $x$, then a value above $x$. For $x=800$ and $D=4$ these three costs are 1, 800 and 261,027 respectively. The large jump in this example is empirical. The theorem only gives a strict inequality.

[Tests](test_reciprocity.py) compare the optimizer with enumeration for every residue at four small parameter choices. They also enumerate every vector with $C(P)\le x$ for $(x,D)=(8,4),(8,8),(32,4)$ against all shifts and both signs of the target. No forbidden root appeared. This optimizer requires the residue as input and does not predict it.

