# Can a prime number of steps help the tensor?

15 December 2026 · [Code](prime_rungs.py) · [Prime examples](results/rung_primes.csv) · [Factor certificates](results/rung_screen.csv)

**Yes, it changes the symmetry.** Our original test already takes a prime number of steps. The beginning and the end are different, however. Imagine copying the values around a wheel. At one point we need to replace the final zero with the starting number. That one change shows up in every frequency of the wheel.

I found a family that keeps the prime step count and makes the cyclic patterns individually accessible if the candidate is prime. It worked algebraically on 24 small primes. All 24 still used every frequency. This particular way to compress the wheel gave no shortcut.

## 1. The prime step count

Put $r=136279841$. Trial division through $\lfloor\sqrt r\rfloor$ proves it prime. Our original $N=9\cdot2^{r+2}-1$ has exponent $r+2$ and **exactly $r$ iterations** after the seed. This follows from the [Lucas criterion](GENERATOR.md#why-exactly-the-primes-survive). The other version that compares against two explicit square roots saves one step. I use the zero endpoint version here.

Suppose $N$ is prime. The $r$ cyclic frequencies correspond to the powers of a primitive $r$th root $\zeta$ in a splitting field over $\mathbb F_N$. For any vector $a$ over the base field, its Fourier values $b_j=\sum_{i=0}^{r-1} a_i\zeta^{ij}$ obey
$$
 b_{Nj}=b_j^N .
$$
This follows by raising the sum to the power $N$ in characteristic $N$. Hence the nonzero frequencies occur in complete orbits of multiplication by $N$ modulo $r$. Since $r$ is prime, every nonconstant orbit has size $\operatorname{ord}_r(N)$.

Fermat's theorem gives $N\equiv 8\cdot9-1=71\bmod r$. The exact order of 71 is $68,139,920=16\cdot5\cdot851749$. Modular powering gives 1 at that exponent and a value different from 1 after division by 2, 5 or 851749. All three divisors are prime. This leaves exactly two nonconstant orbits. The first two entries $345946302$ and $345946302^2-2$ differ, even modulo $N$. Therefore if $N$ is prime the circulant matrix of the trajectory has rank at least **68,139,920** over its field. The Fourier basis diagonalizes that matrix because the $r$ roots are distinct. This is a conditional rank result. It neither settles the large number nor rules out compressed descriptions of a dense vector.

## 2. Engineering a family where the orbits separate

Take any prime $r>11$ with $r\equiv11\bmod30$ and put
$$
 N(k)=k\,2^{r+2}-1,\qquad
 k\equiv9\bmod462,\qquad 4k\equiv1\bmod r,\qquad 1\le k\le 2^{r+2}-3 .
$$
The first congruence makes $k$ odd and gives $k2^{r+2}\equiv39\bmod231$, the same hypothesis as the old generator. Use $w=V_k(9)\bmod N(k)$ computed by binary doubling. The number of Lucas steps after this seed is still $r$. Producing this new seed takes work, increasing with $k$. The second congruence gives $N(k)\equiv8k-1\equiv1\bmod r$. Thus **if $N(k)$ is prime**, the $r$th roots of unity are all in its own field. The transform length matches the number of steps.

At the record step count, the simultaneous solution is
$$
 k=31\,719\,132\,993+62\,961\,286\,542\,j .
$$
I tested $0\le j<65536$ for prime divisors up to one million. For each prime $q$ coprime to the stride, the equation $k\equiv2^{-(r+2)}\bmod q$ selects an arithmetic progression. The primes dividing the stride within the cutoff miss the entire interval. This **ordinary sieve** proved 55,327 composites and left 10,209 unclassified. The [first survivor](results/rung_screen.csv) is $94\,680\,419\,535\cdot2^{136279843}-1$, with 41,024,332 digits. It has no factor through one million. It has received far less screening than the original candidate. No prime result or ranking advantage is inferred. The CSV contains a proper prime divisor or zero for unclassified rows.

For each eligible prime $r$ through 500 I checked the first 64 members. Among 768 candidates, 24 passed the exact Lucas test. For each prime I constructed $\zeta$ by powering small bases to $(N-1)/r$ until obtaining a nonidentity root. I evaluated every Fourier mode and checked the equation below. Each circulant had rank $r$. The least example is $95643\cdot2^{43}-1=841284724923039743$ at $r=41$. These are test fixtures, with no claim of a first discovery. The root construction and the full transform on small primes are diagnostics, not a cheap way to certify an unknown large prime.

## 3. Why the endpoint matters even in the split family

Write $a_i=F_i(w)$ for $0\le i<r$. For a prime member, $F_r(w)=0$, so the cyclic shift satisfies
$$
 a_{i+1\bmod r}=a_i^2-2+w[i=r-1].
$$
The last term repairs the endpoint. With the positive-exponent Fourier convention this gives the exact cyclic tensor equation
$$
 \zeta^{-t}(b_t-w)
   =\frac1r\sum_{j=0}^{r-1} b_j b_{t-j\bmod r}-2r[t=0].
$$
The sum is the contraction of $T_{ij,t}=[i+j=t\bmod r]$ against $b\otimes b$. The starting value cannot be zero, since starting at zero reaches 2 after two steps and stays there in this odd field.

Let $S=\{j:b_j\ne0\}$ and $s=|S|$. Every $t\ne0$ outside $S$ must lie in $S+S$ because the left side there is nonzero. There are at most $s(s+1)/2$ unordered sums. Consequently
$$
 r-1\le s+\frac{s(s+1)}{2}.
$$
Even when every orbit splits, a valid prime trajectory at this length needs **at least 16,508 active frequencies**. This is a lower bound for this cyclic encoding only. The dense small examples do not prove full rank in general.

Reproduce with `python3 prime_rungs.py` and `python3 -m unittest -q test_prime_rungs`. The first command regenerates both data files. All derivations are elementary and independent of any conjecture. The current work is experimental and has no external review.
