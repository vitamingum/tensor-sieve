# What binary search can tell us about the symmetric tensor

15 December 2026 · [Integer model](collision_ladder.py) · [Full-width check](tensor_prefix.cpp) · [Replays](test_collision_ladder.py)

**The 28-query estimate counts lookups given access to arbitrary rungs.** The number of operations needed to answer a lookup remains the bottleneck. Even with instant access, a negative halfway answer leaves both possibilities open. The [18 small examples](results/collision_ladder.csv) include three primes and five composites with the same two negative halfway answers.

There is a sharper target for a future shortcut. A prime forces two of our five traces to coincide by rung **136,279,839**. We can rule out a first collision late in the ladder for a composite. This makes the timing of a collision meaningful. Testing five whole trajectories would cost more than testing one, so the deadline by itself gives no practical acceleration. The record-sized candidate is still unclassified.

## A collision stays a collision

For $N=9\cdot 2^n-1$ with $n=136279843$, set $A=3\cdot2^{(n+1)/2}$, $d=377$. The [symmetric tensor](RANDOM_ACCESS.md#3-making-all-eight-dimensions-respond) has five distinct input expressions
$$
 u_i \in \{9,9+2d,9-2d,9+dA,9-dA\},\qquad
 x_{i,0}=V_9(u_i),\quad x_{i,j+1}=x_{i,j}^2-2\pmod N .
$$
Here $V_9(z+z^{-1})=z^9+z^{-9}$. Include a sixth constant trajectory $x_{0,j}=2$. For any two trajectories,
$$
 x_{i,j+1}-x_{k,j+1}=(x_{i,j}-x_{k,j})(x_{i,j}+x_{k,j})\pmod N.
$$
Consequently
$$
 D_j=\gcd\left(N,\prod_{1\le k<i\le5}(x_{i,j}-x_{k,j})\right),\qquad
 H_j=\gcd\left(N,\prod_{i=1}^5(x_{i,j}-2)\right)
$$
obey $D_j\mid D_{j+1}$ and $H_j\mid H_{j+1}$. A value greater than 1 detects an equality modulo some prime divisor. A proper nontrivial GCD proves compositeness. For the yes/no question covering all 15 comparisons, a single GCD of the combined product suffices.

## An earlier deadline for a prime

If $N$ is prime, all five trajectories reach zero at $n-2$ by the sign conditions proved for the [symmetric construction](RANDOM_ACCESS.md#3-making-all-eight-dimensions-respond). At $n-4$ they must all be roots of
$$
 f(f(X))=X^4-4X^2+2,\qquad f(X)=X^2-2.
$$
A nonzero quartic over a field has at most four roots. Five values force a repeated value. Thus $D_{n-4}=N$ is necessary for a prime. For $n=43$ with the selected coefficient 263 the first pair meets exactly at rung 39. The same argument on the family cannot promise a collision one rung earlier. More generally $m>2^h$ trajectories meeting at zero force a pair to coincide at least $h$ rungs earlier.

The fixed value 2 follows a different timetable. Every prime trajectory first hits 2 at $n$, since its terminal zero leads to $-2$ and then to 2 forever. Thus a hit before $n$ in the fixed-value test rules out primality. An early pair collision alone does not. The prime at $n=13$ has one at rung 6.

## What a late change means

For any odd prime $q$ and two scalar traces in $\mathbb F_q$, a first equality at rung $j\ge1$ requires
$$
 q\equiv\pm1\pmod {2^j}.
$$
To prove this, take roots $z_i,z_k$ of the corresponding polynomials $Z^2-x_{i,0}Z+1$ and $Z^2-x_{k,0}Z+1$. Each root lies in either the group of order $q-1$ or the norm-one group of order $q+1$, since Frobenius fixes or inverts it. At rung $j$ the two $2^j$ powers agree up to inversion.

If the roots belong to a common group, their ratio or product has order exactly $2^j$ by minimality. Otherwise the common power lies in the intersection $\{1,-1\}$ of the two groups. Each original root therefore has power-of-two order. Both have reached 1 by $h=\max(v_2(q-1),v_2(q+1))$, giving $j\le h$. This also applies to the fixed trajectory with root 1.

The [divisor exclusion](GENERATOR.md#minus-side-divisor-lemma) for the original candidate starts at $R=34,074,090$. Therefore a **new** equality modulo any prime divisor at or after $R$ forces $q=N$. This statement concerns first equality for an individual pair modulo an individual prime. In particular, if $D_{R-1}=1$ then the decision at $n-4$ is exact. A prime gives $D_{n-4}=N$ and a composite gives $D_{n-4}=1$. We have not computed $D_{R-1}$.

A shorter proof covering the halfway rung uses the [elementary cutoff](RANDOM_ACCESS.md#2-an-exact-answer-about-the-halfway-tensor) $s=45,426,616$. If $H_{\lfloor n/2\rfloor}=1$, the answer to the fixed-value query remains negative through $n-1$ for both a prime and a composite. A separate endpoint computation would still be needed. Binary search cannot replace that computation by counting the midpoint queries.

## Checks on the actual candidate

Both [the first run](results/tensor_prefix.csv) and [the alternate run](results/tensor_prefix_replay.csv) gave a combined GCD of **1 at rung 128**. All 15 comparisons therefore stayed unequal modulo every prime factor through that rung. Any later first equality would need a factor $q\equiv\pm1\bmod 2^{129}$. This excludes a type of collision and says nothing about small factors that never cause one.

Both runs used exact weighted transforms and different [certified fields](weight_fields.py). The five low 64-bit words, product modulo 1,000,000,007 after reduction by $N$, and GCD agreed. The original seed's low word also matched the [earlier GMP run](results/weight_cold.csv). No claim of a full byte comparison is made. The second run uses the identity $2^n\cdot 9\equiv1\bmod N$ to reduce each product. For $ab=\ell+2^n(9h+r)$ with $0\le\ell<2^n$, $0\le r<9$, reduce by $\ell+h+r2^n$ and at most one subtraction because $a,b<N$. This reduces the measured product and GCD time from 50.786 to 26.318 seconds in these single runs. The corresponding trace loops took 19.927 and 20.341 seconds excluding common table setup. The tests changed both the field and the reduction, so these are not isolated timings of one change.

The [small replay](results/collision_ladder.csv) uses the previously selected coefficients for each exponent. At the midpoint, three of four primes and five of 14 composites had $D=H=1$. All four primes had a pair collision by $n-4$. First hits of 2 occurred at $n$ for all four primes. Negative first-hit indices mean no hit through $n$. The tests also check all trace pairs over odd prime fields through 251 for the first-equality bound.

These are research notes with no external review or claim of priority. Reproduce on macOS with GMP from the project directory.

```sh
sh tools/weights_compile.sh tensor_prefix.cpp tensor_prefix
build/tensor_prefix results/weight_fields.csv
build/tensor_prefix results/weight_compact_fields.csv fold
python3 collision_ladder.py
python3 -m unittest -q test_collision_ladder
```
