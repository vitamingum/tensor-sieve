# Reverse tensor sieve

16 December 2026 · Apple M4, one CPU thread · [Parity prototype](reverse_tensor.py) · [Interval sweep](reverse_window.cpp) · [Mersenne sweep](reverse_mersenne.cpp)

**We can generate a tensor whose only surviving entries are prime indices.** There is a direct cancellation rule for repeated factors. We can query the parity of the primes in a range without listing the entire range. A separate geometric algorithm can generate *every* composite in a narrow interval by grouping possible factors onto lines.

The largest complete interval tested had 100,000 consecutive integers ending at $2^{61}-1$. The largest single Mersenne example was the known prime $2^{89}-1$. The work is exponential in the bit length. No record claim, external review, or historical priority claim is made. These are derivations from elementary arithmetic and tensor contraction. No literature search or theorem about RH or abc is needed.

## The three results to keep separate

| Operation | Outcome | Limitation |
|---|---|---|
| Cancel repeated product patterns | Exact prime mask through 1,000,000 | Dense output takes at least one bit per candidate |
| Query interval parity | Found a prime in $[2,10^{13}]$ using 45 prefix queries | Even parity can hide many primes |
| Generate all factor pairs in strips | All 2,443 primes and 97,557 composites in a 100,000-number window, independently certified | About cube-root scale in the endpoint, plus output and logarithmic factors |

The speedup of 46× below belongs to grouping factor pairs on the Mersenne sweep. It does not measure the parity algorithm or compare favorably with Lucas–Lehmer.

## 1. Cancel every mixed composite

Use the product tensor $M_{abn}=[ab=n]$ on **positive** indices, truncated at $X$. Its contraction over the first two axes defines multiplication of vectors

$$
(f\star g)(n)=\sum_{ab=n} f(a)g(b).
$$

This operation is Dirichlet convolution. The output index denotes the entire candidate number. Compare with the [earlier modular table](zero_product_sieve.py), whose zero slice at each $n>1$ has rank equal to the number of *ordered* proper factor pairs of $n$. Here we include the unit factor and select just $a<b$. Work with parity throughout.

* $B(n)$ counts the pairs $a<b$ with $ab=n$.
* $C(n)$ counts those same pairs with $\gcd(a,b)=1$.
* $Z_j$ has a one precisely at the positive $j$th powers, including 1.

Writing a pair as $a=du,b=dv$ with $\gcd(u,v)=1$ gives $B=C\star Z_2$. Every off-diagonal contribution to $Z_j\star Z_j$ occurs twice, leaving $Z_{2j}$ in characteristic two. Thus

$$
 B\star Z_2\star Z_4\star Z_8\star\cdots\star Z_{2^s}
 = C\star Z_{2^{s+1}}.
$$

Stop when $2\cdot 2^{2^{s+1}}>X$. The only multiplier that contributes is then 1, since $C(1)=0$. The tensor axes are the original pair followed by independent indices $d_1,d_2,\ldots$ whose powers are $2,4,8,\ldots$. The formula generates outputs for all candidates at once. It requires no prime list and no factorization of any input.

**Why the surviving bits mean prime powers.** Each distinct prime power dividing $n$ with its full multiplicity must go entirely to one side of a coprime pair. For $n>1$ this gives $2^{\omega(n)-1}$ unordered pairs. That count is odd exactly when $n$ has one distinct prime factor. Clear all perfect powers $d^k$, $d,k\ge2$, including powers of composite bases. Only primes remain.

For example, 12 has three unordered pairs $(1,12),(2,6),(3,4)$. The first parity bit is one. The square axis contributes a second one from $12=2^2\cdot3$ and switches it off. At 47 there is only $(1,47)$ and no correction. At 49 there is only $(1,49)$ with strict ordering, so the final perfect-power correction matters.

The [Python prototype](reverse_tensor.py) creates the first mask by XORing whole rows. For row $a$, the bit positions start at $a(a+1)$ and advance by $a$. A geometric sum forms the entire mask with one big-integer division and a shift. The extra axes move each previous bit at $n$ to positions $nd^j$, combining overlaps by XOR. A short description of a row does not make the big-integer division constant cost.

[Measured stage counts](results/reverse_masks.csv) for a million positions were 147,565 after the unordered product, then 87,853, 79,341, 78,737 and 78,734 after powers 2, 4, 8 and 16. Clearing perfect powers left 78,498 primes in 0.56 s. Every bit agreed with an independent ordinary sieve.

## 2. A binary search that can actually choose a half

Let $B_*(x),C_*(x),P_*(x)$ be the parities of the sums of $B,C$ and the prime indicator through $x$. Use zero below 2. Define $r=\lfloor\sqrt x\rfloor$. Then

$$
B_*(x)=\sum_{i=1}^r\lfloor x/i\rfloor-r(r+1)/2\pmod 2,
$$
$$
C_*(x)=B_*(x)\oplus\bigoplus_{d=2}^{\lfloor\sqrt{x/2}\rfloor} C_*(\lfloor x/d^2\rfloor),
\qquad
P_*(x)=C_*(x)\oplus\bigoplus_{k=2}^{\lfloor\log_2 x\rfloor} P_*(\lfloor x^{1/k}\rfloor).
$$

The first identity sums the lengths of the rows. The second rearranges the common-divisor decomposition. The last removes all powers with exponent at least two, because each prime power has a unique prime base and exponent.

If $P_*(H)\ne P_*(L-1)$, the interval has an odd prime count. At a split exactly one half has odd count. One new prefix query tells us which one, and the odd half must contain a prime. Iterating proves primality at a singleton. This can return any prime. It does not promise the first prime. If the initial bits agree, the algorithm reports even parity, with no conclusion of emptiness.

[The prefix implementation](reverse_prefix.cpp) caches equal arguments. For the square recursion, distinct arguments above a base table of size $Y$ have the form $\lfloor x/k^2\rfloor$ with $k\le\sqrt{x/Y}$. Repeated floors compose exactly. For an argument $v$, directly handle $d$ up to $\lfloor v^{1/3}\rfloor$, then group larger $d$ by their common quotient $u=\lfloor v/d^2\rfloor$. The last $d$ in a group is $\lfloor\sqrt{v/u}\rfloor$. Even-length groups cancel.

The remaining cost is the hyperbola sum. Beyond a constant times $v^{1/3}$ use the blocks in Section 3. For $i=c+j$ the value
$T(j)=\lfloor Bv/(c+j)+Aj\rfloor$
takes at most four successive integer values and changes direction at most once. Split at its turn and use binary search for its constant runs. On a run the summand is $\lfloor(T-Aj)/B\rfloor$. Reverse the run and use the Euclidean algorithm for a sum of linear floors. All root estimates are corrected by integer comparisons.

With polylogarithmic factors suppressed, this costs $v^{1/3}$ per argument. Summing over $k$ costs $O(x^{1/2}Y^{-1/6})$ up to logarithms. Balancing with the base-table cost gives $Y$ of order $x^{3/7}$. The extra exponent-root subqueries are smaller and compose by multiplication of exponents. These are word-operation estimates with $O(\log x)$-bit words. The code uses fixed widths and caps its endpoint below $2^{62}$.

[Query log](results/reverse_queries.csv) · The search from 2 through ten trillion returned 3,430,493,315,621 in 0.572 s, including setup, with 45 outer queries and 139 distinct prime-prefix evaluations after recursion. Independent trial division verified the result. On the final 100,000 integers through $2^{61}-1$, 19 outer queries found 2,305,843,009,213,662,679 in 73.74 s. The latter search is much slower than generating the entire short interval below. Neither timing means that all preceding integers were individually classified.

## 3. Generate an entire short interval by covering products with lines

The [window implementation](reverse_window.cpp) works over the integers. For each hit $xy=n$, $2\le x\le y$, add two to the rank if $x<y$ and one if $x=y$. Save the least $x$. This handles all repeated factors. A zero rank at the end proves primality by complete coverage.

Write $[L,H]$ for the interval, $C=\lfloor H^{1/3}\rfloor+1$, and assume $H-L<C$. Handle small $x$ by generating the row from $\max(x,\lceil L/x\rceil)$ to $\lfloor H/x\rfloor$. Above a fixed multiple of $C$ process blocks $x=c+j$, $0\le j<J$, where $J=\lfloor c/C\rfloor$ clipped to the remaining rows through $\lfloor\sqrt H\rfloor$.

Take the last continued fraction convergent $A/B$ of $H/c^2$ with denominator $B\le J$. Then $|A-BH/c^2|\le1/J$. This follows by writing the exact ratio between consecutive convergents with the next denominator greater than $J$, or by exact equality for a terminating approximation. Every possible product $n=xy$ in the window gives an integer $t=B y+A j$. In fact

$$
t=\frac{Bn}{c}+\left(A-\frac{Bn}{c^2}\right)j+\frac{Bn j^2}{c^2(c+j)} .
$$

The same expression with $n=L$ gives a lower bound strictly above $BL/c-1$. With $n=H$ it gives an upper bound strictly below $BH/c+2$, because $BJ^2H/c^3<1$. The upper envelope is convex, so its maximum occurs at an endpoint. Thus

$$
\lfloor BL/c\rfloor\le t\le
\max\left(\lfloor BH/c\rfloor,\lfloor BH/(c+J-1)\rfloor+A(J-1)\right).
$$

As $B(H-L)/c<1$, there are at most four lines. The argument for the prefix sum also uses the convex envelope, with the same estimate on its variation.

For each line solve $Aj\equiv t\bmod B$. Its points are $(x_0+Bk,y_0-Ak)$. Their products form a concave quadratic in $k$. Split at the peak, binary search on both monotone sides and generate exactly the part inside the band. Short lines use direct comparisons. Every pair has a unique block, line and position. There are $O(C\log H)$ blocks because the step grows proportionally to $c/C$. Including continued fractions and searches, the work is $O(C\log^2 H+K)$ for $K$ emitted pairs. Storage for the output is linear in the interval length. Costs for word arithmetic should be included separately at larger bit lengths.

### Measured batch results

The [timing runs](results/reverse_windows.csv) compare identical rank and least-factor outputs, with cut zero denoting a direct sweep of all smaller factors. Times are medians of three per implementation, including output allocation and accumulation, excluding file export and the separate audit. Cut 64 means use direct rows through $64C$ or the square root, whichever comes first.

| Upper endpoint | Integers | Primes | Grouped | Direct rows | Direct / grouped |
|---|---:|---:|---:|---:|---:|
| $2^{41}-1$ | 8,192 | 285 | 1.16 ms | 1.12 ms | 0.96× |
| $2^{53}-1$ | 100,000 | 2,756 | 29.97 ms | 53.10 ms | 1.77× |
| $2^{61}-1$ | 100,000 | 2,443 | 207.38 ms | 757.63 ms | 3.65× |

For the last interval, 84,551,871 direct rows and 6,012,640 lines covered 1,518,500,248 possible smaller factors. The two files of ranks and least factors matched byte for byte. We also compared 650 smaller bands containing 1,978,575 entries against direct rows. This baseline computes every factor-pair count. A prime-only sieve can omit work that a full rank calculation requires.

[Every verdict](results/reverse_window_61.csv) is independently checkable. [The audit](audit_reverse.py) verifies 97,557 proper divisors by division. For all 2,443 survivors the [certificate file](results/reverse_certificates.json) supplies a recursive factorization of $n-1$ and a unit of order $n-1$. The checker verifies the power, the GCDs for every distinct prime divisor of the order, and each smaller prime recursively down to 2. Modulo any prime divisor of $n$, the unit would have order $n-1$, forcing that divisor to be at least $n$. The certificate producer runs only after the sieve.

## 4. Mersenne-specific compression

For $N=2^p-1$ with odd prime $p$, every prime factor $q$ has order of 2 equal to $p$ modulo $q$. Hence $2p$ divides $q-1$. All positive divisors of $N$ are 1 modulo $m=2p$. If $xy=N$, then $(x-1)(y-1)$ is divisible by $m^2$. This forces a second constraint

$$
x+y\equiv N+1\pmod{m^2}.
$$

Set $R=(N+1)\bmod m^2$. In a block $x=c+mj$ with $c\equiv1\bmod m$ and the same length $J=\lfloor c/C\rfloor$ as before, put $z=(x+y-R)/m^2$. Approximate $(N/c^2-1)/m$ by $A/B$ with the same denominator rule. Then $t=Bz+Aj$ must be integral. The exact identity is

$$
t=\frac{B(N/c+c-R)}{m^2}
 +\left(A-\frac{B(N/c^2-1)}m\right)j
 +\frac{BNj^2}{c^2(c+mj)}.
$$

The last two terms together lie strictly between $-1$ and 2. Therefore **at most three lines** cover the block. Each line gives

$$
(B+mA)x+By=m^2t+mAc+BR=:S.
$$

An integer solution requires $S^2-4B(B+mA)N$ to be a nonnegative square. [The code](reverse_mersenne.cpp) rejects impossible squares modulo 4096, checks remaining square roots exactly and verifies both possible roots by divisibility and block membership. It handles small $x$ by direct rows and covers all possible proper pairs since $N$ is nonsquare. It uses 128-bit arithmetic and is limited to prime exponents through 89. The bound is an implementation choice. In particular $B(B+mA)\le N/C^2+m$ follows from the approximation, keeping the product in the discriminant within range. The code checks the line size before squaring.

### Timings and comparison

[Matched runs](results/reverse_compare.csv), in milliseconds. Both implementations check the entire set of smaller factors congruent to 1 modulo $2p$ and report every divisor. Neither stops on the first factor. Each column uses three timings for the median. The line sweep uses cut 32.

| $p$ | Direct sweep | Grouped sweep | Direct / grouped |
|---:|---:|---:|---:|
| 61 | 36.26 | 3.06 | 11.87× |
| 67 | 326.50 | 13.66 | 23.90× |
| 73 | 2,973.24 | 64.59 | 46.03× |

[All 23 runs](results/reverse_mersenne.csv) through exponent 89 agreed with Lucas–Lehmer, and the independent certificate audit recovered exactly the same complete smaller-divisor lists. At 89 there were 139,770,270,201 possible smaller factors in the progression. The grouped sweep used 153,209,788 direct checks, 32,708,554 blocks, 50,256,589 lines and 13,959,504 square-root tests. No proper factor was possible. The single run took 3.618 seconds. The [earlier local benchmark](results/primality_speed.csv) measured 2.70 microseconds for folded Lucas–Lehmer on the same known prime. These runs are from different experiments. For a single primality decision, this reverse method is still vastly slower.

## 5. What would change the record search?

For the four [screened neighbors](results/paired_screen.csv) at heights 137,000,691 and 137,001,051, assume the previous screen excluded all prime factors below $L=10^9+1$. At an individual target every nontrivial coordinate in a contributing product must be at least $L$. All remaining terms beyond the axis $d^{2^{22}}$ vanish there because $L^{1+2^{23}}$ exceeds the target, including the base pair whose product is at least $L$. Thus 22 extra axes suffice symbolically. **The number of feasible entries per axis is the obstacle.** Even a cube-root sweep at 41,241,319 digits has a scale around $10^{13{,}747{,}106}$ before logarithmic factors. The special $2p$ restriction above does not apply to these paired candidates. Their primality is unresolved.

The next target is a way to evaluate the parity of the first unordered product mask together with its square corrections at a structured index with work polynomial in the bit length. The cancellation proof has removed the need to explicitly classify repeated prime factors. The current block algorithm still has to cover the product boundary.

## Reproduce

The Python code uses the standard library. The native code uses C++17 with 128-bit integer support. Run from this directory.

~~~sh
python3 reverse_tensor.py 49
sh tools/build_reverse.sh
build/reverse_prefix check
build/reverse_window check
build/reverse_mersenne check
python3 -m unittest -q test_reverse
python3 audit_reverse.py
~~~

The following queries request one prime by parity, all ranks in a narrow interval, and the complete list of proper divisors up to the square root for a Mersenne number. A zero in the prime_or_zero field means even parity, which is inconclusive.

~~~sh
echo "2 10000000000000" | build/reverse_prefix
echo "2305843009213593952 2305843009213693951 64" | build/reverse_window build/window.csv
echo "89 32" | build/reverse_mersenne
~~~

Run `python3 reverse_study.py` to repeat the timing and certificate experiments. It overwrites the reverse-sieve results and can take several minutes. The comparison table for Lucas–Lehmer is an input from the previous experiment.

