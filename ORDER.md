# Checking the last steps exactly before folding a prime claim

15 December 2026, Pacific time · Experimental implementation, proof argument and measurements

**What changed.** A computer that has already tested a number can save checkpoints. Another computer can check a short summary of those checkpoints by replaying the end exactly and combining earlier steps with unpredictable weights. On the known Proth prime $7\cdot2^{88066}+1$, checking a compact transcript took 0.434 s against 6.234 s for a fresh deterministic retest. Producing the checkpoints and compact transcript still took about 6.79 s. This speeds up a second look. It gives no record discovery, no shortcut to the initial search and no deterministic substitute for an independent record confirmation.

## Where the ideas come from

* [Krzysztof Pietrzak, Simple Verifiable Delay Functions, ITCS 2019](https://doi.org/10.4230/LIPIcs.ITCS.2019.60) is the source of the midpoint and random challenge fold. [GIMPS describes related proofs](https://www.mersenne.org/various/math.php) for checking probable-prime computations.
* [Hoffmann, Hubáček, Kamath and Pietrzak, Certifying Giant Nonprimes](https://opencryptology.org/2023/238) address low-order errors for Proth compositeness claims. [Charlotte Hoffmann's thesis, Chapter 6, Lemma 7](https://research-explorer.ista.ac.at/download/20920/20922/2025_Hoffmann_Charlotte_Thesis.pdf#page=108) gives a general bound on losing prime powers in the order of an error during a fold. The elementary two-power argument below uses this same principle. [Section 6.5](https://research-explorer.ista.ac.at/download/20920/20922/2025_Hoffmann_Charlotte_Thesis.pdf#page=117) distinguishes positive primality claims from the non-primality application.
* The specific construction investigated here is an exact terminal check that forces a large power of two in the order of any false positive claim, in both groups below. I have not established priority, obtained external review, or formally verified the argument. The proof concerns the primality implication only. It does not authenticate every checkpoint of a computation on a number that is already prime.
* The checkpoints form an array indexed by binary choices in a tree. Each fold combines two corresponding layers. In formal additive exponent coordinates the weights are products of two-entry vectors, a rank-one tensor. The implementation uses group operations and never needs those exponent coordinates. This representation helps build the summary. The speedup uses established exponentiation proof techniques and does not require the arithmetic tensor geometry manuscripts.

## Two prime tests with the same endpoint

Let $T=n-1$. In both families the target is $x^{2^T}=-1$.

1. For $N=k2^n+1$, even $n$, $1\le k<2^n$, $k\equiv1\bmod6$, take $x=3^k$ in the unit group modulo $N$. If $N$ is prime then $N\equiv5\bmod12$ makes 3 a quadratic nonresidue. Euler's criterion gives the endpoint. See [Proth's theorem](https://mathworld.wolfram.com/ProthPrime.html).
2. For $N=2^n-1$, odd $n\ge7$, take $x=2+\sqrt3$ in the norm-one group of $(\mathbb Z/N)[z]/(z^2-3)$. If $N$ is prime then $N\equiv7\bmod12$ makes 3 nonsquare. Frobenius exchanges $x$ and $x^{-1}$. Since $(1+x)^2=6x$, raising $6=(1+x)^2/x$ to $(N-1)/2$ gives $x^{-(N+1)/2}$. The symbol of 6 is $-1$ since 2 is square. This gives the endpoint. See also [Conrad on Lucas–Lehmer](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/lucas-lehmer-test.pdf).

For a composite, fix a prime factor $q\le\sqrt N$. Reduce the calculation modulo $q$. The first group's order is $q-1$. In the second family $q$ is neither 2 nor 3. The reduced norm-one group has order $q-1$ in the split case and $q+1$ in the field case. These statements follow from the two reciprocal components in the split algebra or the norm map in the quadratic finite field. In either family the order is strictly below $2^n$, so its two-part divides $2^T$. The exact endpoint is impossible because it would require order $2^{T+1}$. The verifier does not need to know $q$.

## Why check the tail?

Choose $R$ rounds and $b$ challenge bits. Set $s=Rb$, $t=T-s\ge2^R$. A purported checkpoint $y$ must satisfy

$$
y^{2^s}=-1.
$$

The verifier checks this by $s$ actual squares with no randomness. It also checks group membership of all inputs, including invertibility or the norm-one condition. Those checks matter. A zero outside the group would invalidate cancellation.

Suppose a composite passes the tail check. For an element $z$ modulo the small factor, write $D(z)=v_2(\operatorname{ord}(z))$. Then $D(y)=s+1$ but $D(x^{2^t})\le T-t=s$. In an abelian group the product of two elements of unequal two-order levels has the larger level. Consequently

$$
D(x^{2^t}/y)=s+1.
$$

That is the reason to move the claimed endpoint back. The initial error is forced to have high order, even if other elements of the group have very low order. The proof uses the elementary small-factor bound alone, independently of [the quarter-depth divisor result](QUARTER.md).

## The fold and its error bound

For a claim $X^{2^t}=Y$, if $t$ is odd first replace $X$ by $X^2$ and subtract one from $t$, preserving the error. Write $t=2h$ and $E=2^h$. Obtain a proposed midpoint $m$ before choosing a uniform $b$-bit challenge $c$. Replace the claim by

$$
(X^c m)^{2^h}=m^cY.
$$

An honest $m=X^E$ preserves truth. After $R$ rounds, directly check the remaining squares. Write $A=X^E/m$, $\delta=X^{E^2}/Y$. The new error is $\delta'=\delta A^{c-E}$.

Suppose $D(\delta)=d\ge b$. If $D(A)<d$, the level cannot fall. Otherwise any two challenges making the new level at most $d-b$ would give $D(A^{c_1-c_2})\le d-b$, forcing $2^b\mid c_1-c_2$. There is at most one such challenge in the allowed range. Getting from $s+1$ to zero in $R$ rounds requires at least one drop of $b$ or more. A union bound gives false acceptance at most $R/2^b$ with fresh independent challenges, even for adaptive midpoints fixed before their own challenges. This is an upper bound for a fixed composite under the stated assumptions, not a posterior probability of primality.

**Two separate implementations** in [guarded_order.py](guarded_order.py) use $b=144$.

* **Raw tree.** The prover supplies $2^R$ group elements before the verifier generates fresh challenges. Each level sends paired future checkpoints $U,V$ to $U^c V$. This is the same operation on the two possible continuations of an honest chain. It yields the next midpoint for the folded claim. The bound above assumes ideal independent uniform challenges. The implementation uses Python's system randomness.
* **Compact transcript.** The prover keeps only $y$ and one folded midpoint per round, $R+1$ elements. Challenges are derived by SHAKE256 from an unambiguous encoding of the family, parameters, endpoint, preceding midpoints and challenges, current index and midpoint. This is a Fiat–Shamir variant. In a random-oracle model each fresh query fixes the input state and midpoint before its answer. Across $Q$ prover queries and $R$ verification queries, the same drop argument bounds success by $(Q+R)/2^b$ for the specified parameters. The transcript includes prior challenges, so the state is determined even for queries made out of sequence. This is a model-dependent research argument. A fixed hash function does not provide the raw tree's unconditional random-challenge guarantee.

## Measurements and controls

Three runs per known prime on the local Apple M4. Times are separate medians in seconds. The Proth baseline and checker use the same specialized GMP Montgomery kernel. The Mersenne baseline uses compiled GMP scalar Lucas–Lehmer. Its checker and producer work with pairs. The compact check includes decoding the in-memory bytes, membership tests, transcript hashing, the exact tail and the folded check. Raw checking starts with the in-memory point array. Disk and network transfers are excluded.

| Candidate | Direct retest | Tree generation | Extra compression | Raw check | Compact check | Direct / compact |
|---|---:|---:|---:|---:|---:|---:|
| $2^{19937}-1$ | 0.172 | 0.387 | 0.153 | 0.228 | 0.079 | 2.17× |
| $2^{44497}-1$ | 1.160 | 2.621 | 0.504 | 0.756 | 0.284 | 4.08× |
| $7\cdot2^{54486}+1$ | 1.893 | 1.891 | 0.250 | 0.430 | 0.173 | 10.93× |
| $7\cdot2^{88066}+1$ | 6.234 | 6.248 | 0.544 | 0.975 | 0.434 | 14.37× |

The largest Proth example has a 66,054-byte compact transcript. Generation plus one compact check took about 7.23 seconds versus 12.47 for two ordinary tests, using the medians. For the largest Mersenne example the same comparison favors two ordinary tests. The small cases include slowdowns. [Known Proth exponents](https://oeis.org/A032353) and [known Mersenne exponents](https://www.mersenne.org/primes/) are validation fixtures. This is no comparison to an optimized production proof system. No record-size speedup was measured.

[Benchmark data](results/order_time.csv) · [Compact proofs](results/order_proofs.csv) · [Native arithmetic](order_kernel.cpp) · [Independent reference](guarded_order.py)

Three [composite controls](results/order_false.csv) have $c=b2^h$, $N=1+c^3$. The code constructs $y$ by combining two residues modulo $1+c$ and $1-c+c^2$. The exact tail passes even at 432 squares. Both complete verification methods reject all three. [Tiny cyclic groups](results/order_toy.csv) allow exhaustive optimization over midpoint errors at each state. With two rounds and four challenge bits per round, the maximum acceptance fraction for an initial error of order two is $3/4$. For an initial error of order $2^9$ it is $31/256$, below the bound $2/16$. These deliberately small parameters are for testing the argument.

## Reproduction

~~~sh
sh tools/build_cpu.sh
python3 -m unittest -q
python3 order_study.py replay
python3 order_study.py reference
python3 order_controls.py build
python3 order_study.py run build
~~~

The reference replay uses only standard Python integer arithmetic and takes longer. The local native code assumes 64-bit GMP, a C++17 compiler with 128-bit integer support and small experiment inputs. [The tests](test_order.py) include odd chain lengths, malformed points, endpoint controls and comparisons of both arithmetic paths.
