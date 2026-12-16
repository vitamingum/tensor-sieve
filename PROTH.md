# A record-sized search outside the Mersenne family

15 December 2026, Pacific time · Local experiment and working proofs

**Follow-up.** [The sixth round](QUARTER.md) shortens the certificate for this batch and gives five additional composite certificates. The counts below are the original sieve results.

**We can iterate over a million candidates in one sieve and verify a supplied primality witness in roughly one third of the usual squarings.** We still need a cheaper witness generator. The test below has not established a new record prime. No candidates were assigned, submitted, or checked for prior searches.

## What implication would be useful?

One literal example is the [Wagstaff form](https://mathworld.wolfram.com/WagstaffPrime.html). For odd $t>1$, primality of $(2^t+1)/3$ implies primality of $t$. If $t=ab$ with $a,b>1$ odd, then $(2^a+1)/3$ is a proper divisor. The implication goes from a much larger number to a smaller one. The converse fails at $t=29$, since $59$ divides $178956971=(2^{29}+1)/3$.

For a record attempt it would help to have a **cheaper sufficient condition**. Below, for a restricted family of $t$, an expression $E(t,a)$ is either 1 or $t$, and **any value above 1 certifies that $t$ is prime**. This removes the need for another primality test of the expression. It still requires an auxiliary input $a$. I have no rule where primality of a much smaller parameter alone forces a new record prime.

## The chosen family

Take $n$ even and $t_i=(6i+1)2^n+1$ for $i\ge1$, with $k=6i+1<2^n$. These are [Proth numbers](https://mathworld.wolfram.com/ProthPrime.html). The choice forces $t_i\equiv5\pmod{12}$, so 3 is a quadratic nonresidue whenever $t_i$ is prime. The deterministic base-3 Proth test then checks

$$
3^{(t_i-1)/2}=(3^k)^{2^{n-1}}\equiv -1\pmod {t_i}.
$$

I chose $n=136279842$ and $1\le i\le 1048576$. Even the smallest candidate exceeds [the GIMPS record $2^{136279841}-1$](https://www.mersenne.org/primes/). Their decimal lengths run from 41,024,322 to 41,024,328. The first example $7\cdot2^{136279842}+1$ is divisible by 1451. The first survivor $43\cdot2^{136279842}+1$ has no prime divisor through one million in this scan. It has no claimed advantage over other survivors.

## Iterating through the candidates using local tensor loss

Form the three-index diagonal tensor $U=\sum_i t_i e_i\otimes e_i\otimes e_i$ of length $m$. Use distinct placements, width one, normalization one and base-two logs. The [arithmetic tensor functional's direct-sum and scaling rules](https://4unitmaths.com/erh-openai.pdf#page=28) give the exact local deficit

$$
m-2^{B_q(U)}=\sum_i(1-q^{-v_q(t_i)})
=\sum_{e\ge1}\frac{q-1}{q^e} A_e,\qquad A_e=\#\{i:q^e\mid t_i\}.
$$

The second identity telescopes for each entry. For $q\ge5$ prime the affected diagonal entries at each level form just one arithmetic progression

$$
i\equiv -(1+2^{-n})6^{-1}\pmod {q^e}.
$$

The first entry, step and count are enough to recover the exact local value **and** identify which candidates have a certified divisor. An empty progression ends all deeper levels. Neither 2 nor 3 ever divides an entry. This computes local data for specified small primes. The unexamined larger primes still prevent us from knowing the full loss.

[The compressed profile](results/proth_profile.csv) has 78,845 progressions. In each row $Q=q^e$, starting at first_i and stepping by $Q$ for hits terms. Every hit has a proper divisor because the search bound is much smaller than every candidate. Multiple hits on one candidate count once. [The verifier](proth_batch.py) checks the start by forward modular powering, confirms the count and absence of missing layers, then reconstructs the least divisor per candidate. No 41-million-digit integers are needed.

| Batch with $q\le 10^6$ | Count |
|---|---:|
| Candidates | 1,048,576 |
| Certified composite | 921,376 (87.87%) |
| Unresolved | 127,200 |
| Additional rejections over the ordinary sieve | 0 |

For rejection alone, $e=1$ suffices. This is a [fixed-exponent sieve](https://primegrid.fandom.com/wiki/Fixed-N_sieve). The local tensor profile also measures higher powers. With four alternating comparisons, [median local Python times](results/proth_time.csv) were 0.143 seconds for the ordinary sieve and 0.352 seconds for the full profile, excluding CSV I/O and verification. Both computed the same least divisors. The comparison is with this implementation on these inputs. It gives no basis to claim better throughput than specialized sieving software. Many surviving composites should be expected.

## A short sufficient test on one candidate

Let $t=k2^n+1$ as above. Choose $r$ with $2r\le n$ and $t<2^{3r}$. The code takes $r=\lceil(n+\operatorname{bitlength}(k))/3\rceil$. Define

$$
d=2^{r-1},\qquad E(t,a)=\gcd(t,a^d+1).
$$

**Claim.** For any integer $a$, $E(t,a)>1$ implies that $t$ is prime. Conversely every prime in this family admits a passing input. The arithmetic argument is a special case of order-based primality certification. No novelty claim is intended.

**Proof.** A prime $q\mid E(t,a)$ gives $a^d=-1\bmod q$. The order of $a$ is exactly $x=2^r$, hence $q\equiv1\bmod x$. If $q<t$, the cofactor is also 1 modulo $x$. Write $t=(1+xu)(1+xv)$ with $u,v\ge1$. Since $x^2\mid t-1$, $x\mid u+v$. Thus $u+v\ge x$ and $uv\ge u+v-1\ge x-1$. Now

$$
t=1+x(u+v)+x^2uv\ge1+x^3,
$$

a contradiction. Therefore $q=t$. If $t$ is prime, take $a=3^{k2^{n-r}}\bmod t$. The quadratic character of 3 and Euler's criterion give $a^d=-1\bmod t$. This proves both directions. An arbitrary failed input is inconclusive. Failure of this specific base-3 construction certifies compositeness.

For a small example, $t=13\cdot2^8+1=3329$, $r=4$, and $a=2699$. Three modular squares give $2699^8\equiv-1\pmod{3329}$, proving primality. The reference construction first used four squarings after computing $3^{13}$.

**Tensor version.** Let $T$ be multiplication in $\mathbb Z[Y]/(Y^d+1)$. Twist its output by multiplication by $a-Y$. The determinant is $a^d+1$. At any odd prime $q\mid t$ the roots are simple. The [local splitting argument](ROUND2.md#why-the-local-formula-survives-a-field-extension) gives $2^{B_q(T_{a-Y})}=d-1+q^{-v}$ with $v=v_q(a^d+1)$. The complementary multiplier $(a^d+1)/(a-Y)$ inside the algebra is an integral geometric sum, with value a unit on the root reducing to $a$ and valuation $v$ on every other root when $v>0$. Its functional is $1+(d-1)q^{-v}$. The same formula at $v=0$ gives $d$. Thus even one positive local loss at a prime of $t$ certifies primality. The complementary multiplier increases the size of a positive loss. Both tests currently require the same modular power or prior local information.

### What is actually shorter?

At the selected record sizes $r$ ranges from 45,426,615 to 45,426,622. Verifying an input costs $r-1$ modular squarings and a GCD. Comparing to $-1$ directly also works. Producing the known input still needs $n-r$ squarings after $3^k$. The sum is exactly $n-1$, as for the ordinary test. The GPU timing of a Mersenne iteration cannot be carried over to these moduli.

There is a concrete constraint on a shortcut. If $t$ is prime then the order of $g=3^k$ is exactly $2^n$. To produce a witness as $g^b$ one needs $v_2(b)=n-r$. In a multiplication-only circuit starting from $g$ and 1, exponents at depth $s$ are at most $2^s$. Such a circuit requires depth at least $n-r$. This still leaves open other arithmetic constructions. A uniformly random nonzero input has probability $2^{r-1}/(t-1)$ of working, since exactly $2^{r-1}$ elements have order $2^r$.

[Small controls](results/proth_small.csv) compare the complete witness construction and base-3 test against independent trial division on 1,188 candidates, with 171 primes and 1,017 composites. All decisions matched. The [unit tests](test_batch_loss.py) separately check arbitrary proposed inputs, the layer sums and every compressed progression.

## Reproduce

~~~sh
python3 proth_batch.py build/proth
python3 -m unittest -q test_batch_loss
~~~

The scan is local. No long primality jobs start from these commands. The remaining research target is a way to select a root of $Y^d+1$ at a prime of $t$ without building it by $n-r$ known squarings. The [Mersenne tensor experiments](TENSOR_LOSS.md) identify the obstruction to using a simple rank or degree test for this purpose.
