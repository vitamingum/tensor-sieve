# Checking a projected order witness in parallel

15 December 2026 · Research draft · [Exact and randomized verifiers](projected_links.py) · [Five certificates](results/links_proof.csv) · [Standalone checker](replay_links.cpp)

**Result.** On the known prime $7\cdot2^{88066}+1$, an exact check took 0.293 seconds with eight local workers, versus 6.235 seconds for a fresh single-worker Proth test. The speed ratio was 21.3. A single worker checking the same evidence took 1.580 seconds. Producing the evidence still cost 6.222 seconds. The main practical gain is in independent confirmation. There is no demonstrated gain in finding the first positive result.

I also get a tight work and depth bound for checks built only out of group products and equalities. It explains why packing arbitrarily many intermediate group elements into such a proof cannot remove the total work needed to force high order. The bound has a narrow model, specified below. It is not a general lower bound on primality testing. These arguments are not formally verified or peer reviewed and I make no priority claim.

## 1. The deterministic certificate

Let $N=k2^n+1$ with $k=7$, $n$ even, or $N=9\cdot 2^n-1$ with $n$ odd. Write $r$ for the first depth satisfying the integer [near-quarter inequalities](QUARTER.md#2-divisor-exclusion) with the bit length of the positive coefficient. The specific results used are

* For the plus family, no proper nontrivial divisor is $1\bmod 2^r$. The cube exception is absent.
* For the minus family, no proper nontrivial divisor is $\pm1\bmod 2^r$, by the [minus-side descent](GENERATOR.md#minus-side-divisor-lemma). The odd exponent excludes squares and 9 is not a cube.

The Python plus verifier also supports positive odd coefficients $k\equiv1\bmod6$ in the implementation range, with the cube case removed and an admissible $r$. The standalone checker intentionally accepts just the archived families.

| Family | One step $f(x)$ modulo $N$ | Number of steps $D$ | Required endpoint |
|---|---|---:|---:|
| Plus | $x^2$ | $r-1$ | $-1$ |
| Minus | $x^2-2$ | $r-2$ | $0$ |

Supply $M$ residues $x_0,\dots,x_{M-1}$, append the public endpoint $x_M$, and partition $D$ into $M$ lengths differing by at most one, the longer ones first. Check **every** equation
$$
f^{\circ d_i}(x_i)=x_{i+1}\pmod N .
$$
The verifier chooses the lengths. Since the same encoded residue binds two adjacent intervals, passing implies that iterating from $x_0$ reaches the endpoint. No trust in the start, the other residues or the original computation is needed.

For the plus case every prime $q\mid N$ then sees $x_0$ of exact order $2^r$, hence $q\equiv1\bmod 2^r$. In the minus case write $x_0=z+z^{-1}$ over a splitting field at $q$. The zero endpoint implies $z^{2^{r-1}}=-1$, and Frobenius fixes or inverts $z$. Thus $q\equiv\pm1\bmod 2^r$. Either exclusion forces $q=N$. A failed certificate by itself says only that the evidence failed.

An honest producer uses the ordinary base-3 Proth test or a Lucas trace as in [the signed generator](GENERATOR.md). The minus family uses the constant seed when $n\equiv13\bmod30$, and otherwise chooses an integer $a$ with Jacobi symbols $(a+2\mid N)=-1,(a-2\mid N)=1$ and starts at $V_9(a)$. The same quadratic argument gives the correct endpoint when $N$ is prime. In each family the producer saves the first residue after $n-r$ steps, then the interval boundaries. For the minus case $x_0$ specifies the [rank-one trace projector](PROJECTION_LIMIT.md#2-a-quartic-inside-every-rank-one-trace-projector). Checking the path avoids expanding the projector or recovering its coefficients.

### Timings and what they measure

[Three repetitions](results/links_time.csv) on the local Apple M4 used 32 intervals. The table reports separate medians in milliseconds. The ratio is single-worker direct time divided by eight-worker verification time. These are known prime fixtures from [OEIS A002236](https://oeis.org/A002236) and [OEIS A032353](https://oeis.org/A032353).

| Number | Full test | Producer | Exact, 1 worker | Exact, 4 | Exact, 8 | Ratio |
|---|---:|---:|---:|---:|---:|---:|
| $9\cdot2^{5893}-1$ | 8.73 | 8.74 | 2.34 | 1.09 | 1.10 | 7.96× |
| $7\cdot2^{13496}+1$ | 59.27 | 59.37 | 15.26 | 5.05 | 3.68 | 16.09× |
| $9\cdot2^{35647}-1$ | 696.85 | 696.10 | 178.56 | 49.33 | 36.17 | 19.26× |
| $7\cdot2^{54486}+1$ | 1905.16 | 1890.48 | 486.52 | 127.71 | 92.03 | 20.70× |
| $7\cdot2^{88066}+1$ | 6234.67 | 6221.86 | 1580.15 | 410.22 | 292.77 | 21.30× |

The largest gain decomposes into 3.95× from the short certificate and a further 5.40× from parallel execution. The direct test and verifier use the same native arithmetic per step. Verification includes decoding binary evidence and creating the thread pool. Disk, transmission and hexadecimal conversion are excluded. Producer timings include capturing both the exact and, where applicable, randomized proof points. Differences smaller than the variation between runs, such as a producer appearing slightly faster than a direct run, should be treated as noise.

For the largest example, the exact certificate is 352,288 bytes. Adding the median producer and verifier times gives about 6.515 seconds versus 12.469 seconds for two serial full tests, a **1.91×** improvement in that workflow. The [standalone C++ verifier](replay_links.cpp) independently checked all five exact certificates with generic GMP arithmetic and a separate depth calculation. The timings above use the specialized kernels. The independent checker still relies on the same mathematical divisor lemmas.

The unresolved $9\cdot2^{136279843}-1$ would require 34,074,088 verification steps. With 32 intervals each has at most 1,064,816 steps, and the binary evidence would occupy 545,119,392 bytes. The initial test still requires approximately 136 million steps. Only the sizes were calculated. No such certificate was generated or claimed.

## 2. A work and depth limit for deterministic group checks

The model below asks what the pattern of group operations alone proves at an unknown local cyclic group. It explains one obstacle to a faster projection algorithm. It does not forbid taking advantage of the specific arithmetic of $N$, addition in a ring, field structure, inequations, or a new tensor invariant.

**Model.** A fixed circuit starts with $s$ freely supplied group elements, the identity and the distinguished element $-1$ of order two. It uses $W$ binary group multiplications, counting a square as one multiplication. Let $d$ be the longest path of multiplications. Acceptance is a conjunction of equalities between available results, with optional multiplication by the distinguished sign. There are no free arbitrary inverses, inequalities or extra distinguished elements. Consider the same circuit in cyclic groups of order $2^h$ for variable $h\ge1$. Suppose it can accept for some $h$, but can never accept for $h<r$.

**Claim.** It must have
$$
\boxed{W\ge r-1,\qquad sd\ge r-1.}
$$
These bounds are simultaneously tight up to rounding of depth. Give $s$ checkpoints for an $(r-1)$-squaring chain ending at $-1$, with the intervals as equal as possible.

**Step A, local divisibility.** Write the logarithms of the unknown inputs as a vector $x$ modulo $2^h$. This is a proof device only. Each wire has an integer exponent vector and a sign. Equating wires gives
$$
A x=2^{h-1}c\pmod{2^h}
$$
with rows of $A$ differences of wire vectors and $c$ integral. Take integer Smith form $UAV$, with nonzero diagonal $d_i$, and transform $c$ to $Uc$. A zero row with odd transformed right-hand coefficient would preclude acceptance at every level. For a nonzero row with odd coefficient, solvability is exactly $v_2(d_i)\le h-1$. Even coefficients give no restriction. Thus rejecting all smaller levels requires some $d_i$ divisible by $2^{r-1}$ when $r>1$. The product of nonzero Smith invariants divides every full-rank minor, so some nonzero minor has absolute value at least $2^{r-1}$. This use of local Smith exponents is related to [the earlier tensor calculation](TENSOR_LOSS.md). The certificate proof itself uses elementary group and matrix algebra.

**Step B, work.** Initially the exponent vectors are $0,e_1,\ldots,e_s$. All square minors of rows made of pairwise differences have magnitude at most one. These are incidence matrices with a column removed. Expanding in any row with at most one nonzero entry proves this inductively, and if every row has two then the all-ones vector is in the kernel.

Adding a wire $v=u+w$ at most doubles the maximum absolute minor. In any minor containing differences with $v$, orient these rows with $v$ positive, then subtract one such row from the others. At most one row still involves $v$. Write it as $v-z=(u-z)+(w-0)$ and use linearity of the determinant. Both terms involve only previous wire differences. This bounds every minor by $2^W$.

**Step C, depth.** At depth $d$ every wire vector is nonnegative and has coordinate sum at most $2^d$. Dividing by $2^d$ puts each vector in the simplex spanned by the original $0,e_1,\ldots,e_s$. A scaled row difference is therefore a convex combination of initial differences. Multilinearity bounds a size-$l$ minor by $2^{dl}$, and $l\le s$. This proves both inequalities.

[Exhaustive small checks](results/links_minors.csv) covered 4,552 two-input states with up to five products, retaining distinct depth assignments and omitting duplicate exponent vectors. For each state the code checked all one- and two-row minors formed by wire differences. These are finite checks on the proof, not a substitute for it.

**Scope.** The result applies to the group-only part of an order proof that must force level $r$ irrespective of the particular modulus. It does not prove the quarter bound is optimal for the prime search. In particular, the exact minus test also uses ring subtraction and a trace representation. It would be a mistake to infer a general lower bound on Lucas–Lehmer, on primality testing, or on tensor methods.

## 3. A single randomized contraction

A separate experiment uses the same local order obstruction on the plus family. This is a probabilistic screening check of positive evidence. Use the exact verifier for a deterministic decision. The technique builds on [small-exponent batch verification](https://eprint.iacr.org/1998/007) and the [previous repeated-squaring experiment](ORDER.md). A small-exponent argument for a prime-order group would not by itself suffice here because the group order is unknown.

Take $b=128$, choose $m\ge2$ and $\ell=\lceil(r-b)/m\rceil$ with $b+m\ell\le n$. The producer supplies $x_0,\ldots,x_m$ spaced $\ell$ squares apart, ending $b-1$ steps before $-1$. Check $x_m^{2^{b-1}}=-1$ exactly. With the entire message fixed, draw independent fresh $c_0,\ldots,c_{m-2}$ uniformly from $1,\ldots,2^b$ and set $c_{m-1}=1$. Contract the two rows of adjacent checkpoints with the same weights in multiplicative notation,
$$
L=\prod_{i<m}x_i^{c_i},\qquad R=\prod_{i<m}x_{i+1}^{c_i}.
$$
Require $\gcd(L,N)=1$ and $L^{2^\ell}=R\bmod N$. Positive exponents ensure the single gcd checks every point except the already verified endpoint. The implementation uses [windowed bucket products](link_kernel.cpp) to avoid independent exponentiation of every factor.

**Error bound for a fixed composite.** Reduce at any prime $q\mid N$ and write $D(x)=v_2(\operatorname{ord}_q x)$. All elements have $D<r$ by the divisor exclusion, while $D(x_m)=b$. For errors $e_i=x_i^{2^\ell}/x_{i+1}$, at least one must have $D(e_i)\ge b$. Otherwise, moving backwards from $x_m$, the two-order level increases by $\ell$ per interval since multiplying by an element with strictly smaller level cannot change the larger level. This would give $D(x_0)=b+m\ell\ge r$.

If only the last error reaches that level, its fixed coefficient 1 makes cancellation impossible. Otherwise condition on every random coefficient except one whose error has level at least $b$. At most one of its $2^b$ possible values can give cancellation, since the order of that error is divisible by $2^b$. The acceptance probability for a fixed composite is therefore at most $2^{-128}$. This is a per-check bound with fresh randomness after immutable input, with no hash-model assumption. It does not authenticate arbitrary statements about the computation of a number already prime.

### Sharpness on an actual composite

Set $a=1411\cdot2^{128}$, $N=1+a^5$. The coefficient $1411^5$ is admissible at $n=640$, with $r=209$. Factoring a sum of fifth powers gives $N=(a+1)(a^4-a^3+a^2-a+1)=uv$. The [control](link_control.py) constructs $T$ by combining $3^{(u-1)/2^{128}}\bmod u$ and $13^{(v-1)/2^{128}}\bmod v$. It checks $T^{2^{127}}=-1\bmod N$ directly without assuming either factor prime.

Take $m=3$, $\ell=27$ and $z=T^{(2^{27}-1)^{-1}\bmod2^{128}}$. Supply $(1,1,z,T)$. The combined equation passes exactly when $c_1=1\bmod2^{128}$, independently of $c_0$. This gives a 693-bit composite attaining the probability bound, and shows concretely why reusing predictable weights is unsafe. The exact verifier rejects the claim.

With ten intervals on the 88,066-exponent example, this one-worker randomized check used 121,099 bytes and took 0.295 seconds at the median. It was about as fast as the eight-worker exact check here. The two checks have materially different guarantees. Randomness buys a different trade-off and does not shorten discovery.

## Reproduction

The build requires the same GMP and C++17 setup as the previous rounds. The first two check commands replay the existing archive. The benchmark command overwrites timing and certificate CSVs.

~~~sh
sh tools/build_cpu.sh
build/replay_links < results/links_proof.csv
python3 study_links.py check
python3 link_control.py
python3 link_bound.py
python3 study_links.py run
python3 -m unittest -q
~~~

All calculations ran locally on known fixtures. No assignments were acquired, results submitted or paid resources used.
