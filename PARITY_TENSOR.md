# A binary tensor that loses almost all its rank on composites

16 December 2026 · Apple M4 · Working derivation, with no claim of historical priority or external review.

**The gap is large. Computing the witness remains expensive.** For the four screened numbers $9\cdot2^h\pm1$ at $h=137{,}000{,}691$ and $137{,}001{,}051$, a prime gives full rank. A composite gives less than one billionth of full rank, conditional on the [existing small-factor screen](results/paired_screen.csv). The proof below gives a specific tensor for each number immediately. It leaves their actual ranks unknown.

I used the idea of forcing a contradiction between local and global information. The argument here uses parity, modular arithmetic and ordinary matrix rank. It does not invoke an arithmetic tensor geometry theorem, RH or abc.

## What the tensor counts

Let $N>1$ be odd and choose a unit $a$ whose Jacobi symbol $(a/N)$ is $-1$. We can check this symbol by Euclid's algorithm. For the Mersenne examples take $a=-1$. For the paired family take $a=13$, as the [generator](PAIRED_GENERATOR.md) establishes by the residues $5,6,7,8$ modulo 13 and quadratic reciprocity. All four classes are nonsquares modulo 13.

Take one representative $x=1,\ldots,(N-1)/2$ of each pair $x,-x$, a binary axis $b$, and an output $j=0,\ldots,N-1$. Put

$$
T_{xbj}=[j\equiv a^b x^2\bmod N],\qquad
u_j=\sum_{x,b} T_{xbj}\pmod2 .
$$

Each hit flips a bit. Two hits cancel. The output at zero always cancels. Copy each remaining bit onto a diagonal matrix $D_{jk}=[j=k]u_j$ for $1\le j,k<N$. Its rank over $\mathbb F_2$ is exactly the number of ones. This diagonal step expresses the count as a rank. It supplies no free way to evaluate the count.

**Prime case.** The representatives hit every nonzero square once, and multiplying by $a$ hits every nonsquare once. Thus $D$ is the identity. For any composite with at least two distinct prime factors, every unit output is zero by the argument below. For a prime power $q^e$, $e>1$, output $q$ is missing. Consequently full rank is equivalent to primality on the stated domain. Squares admit no Jacobi symbol of $-1$ and can be rejected separately. The code requires a valid multiplier and never treats failing to find one as a verdict.

## Where the loss comes from

Factor $N=\prod q^{e_q}$ for the proof only. Call $q$ active if $(a/q)=-1$. For each $q^e$ a nonzero target of valuation $2s<e$ has either no square roots or $2q^s$ roots modulo $q^e$. Divide out $q^{2s}$, lift the two simple unit roots one digit at a time and count the $q^s$ free choices. An odd valuation is impossible. The zero target has $q^{\lfloor e/2\rfloor}$ roots, an odd number.

The Chinese remainder theorem multiplies the counts across prime powers. Two or more nonzero components give a multiple of four roots for each sign of the multiplier. Pairing $x$ with $-x$ divides each count by two, leaving even parity. Only targets supported on a single prime power can survive. At that component an inactive multiplier produces equal parities that cancel. An active multiplier covers both unit square classes exactly once in parity for each even valuation.

Thus the entire mask $U(X)=\sum_{j=0}^{N-1}u_jX^j$ has an exact description in $\mathbb F_2[X]$. Write $S_d(X)=\sum_{i=1}^{N/d-1} X^{di}$ for $d\mid N$. Then

$$
\boxed{\displaystyle U(X)=\sum_{q\ \mathrm{active}}\ \sum_{j=1}^{e_q} S_{N/q^j}(X).}
$$

Indeed, on a nonzero component of valuation $v$ at $q$, exactly $v+1$ of the nested progressions include that output. The surviving count is

$$
\mathrm{rank}(D)=\sum_{q\ \mathrm{active}}(q-1)
 \sum_{s=0}^{\lfloor(e_q-1)/2\rfloor} q^{e_q-1-2s}.
$$

There are $t=\sum_{\rm active}e_q$ progression terms. The Jacobi condition makes $t$ odd. Even when $t=1$, the single progression can be very sparse. For $2047=23\cdot89$, $a=-1$, only 23 is active. The surviving entries are precisely $89,178,\ldots,22\cdot89$.

## Record-scale upper bound

Suppose every prime factor is at least $L$ and $N$ has at least two distinct prime factors. The rank is at most $\sum (q^e-1)$. With just two prime factors counted with multiplicity, both distinct, exactly one is active and the fraction of surviving nonzero positions is below $1/L$. With three or more factors counted with multiplicity, group the prime powers into two nonempty products $A,B$ with $A\ge L$ and $B\ge L^2$. This is possible even with only two distinct primes. Merging increases the upper bound since $(u-1)+(v-1)\le uv-1$. Hence

$$
\frac{\mathrm{rank}(D)}{N-1}
\le\frac{A+B-2}{AB-1}<\frac1A+\frac1B\le\frac1L+\frac1{L^2}.
$$

For $L=10^9+1$ the last expression is strictly below $10^{-9}$. This uses the prior scan through a billion, not a new scan. The four paired candidates cannot be proper powers. For $h\ge9$ the lower sign is 7 modulo 8. If the upper sign were a square, two consecutive positive integers would have product $9\cdot2^{h-2}$. The even one would be at least $2^{h-2}$ and the odd one at most 9, impossible. For an odd power $b^k$ with $k\ge3$ odd and $b\ge3$ odd, the odd quotient $(b^k-1)/(b-1)$ is at least 13 on the upper side. The odd quotient $(b^k+1)/(b+1)$ on the lower side exceeds 9 except at $(b,k)=(3,3)$, where it equals 7. Neither divides 9. For Mersennes with odd prime exponent the corresponding odd quotient would have to divide 1, and squares are again excluded modulo 8.

## Compressing the evidence

Fold positions into $m$ buckets by computing $U_m=U\bmod(X^m-1)$. Compare with $S_1$ folded the same way. A mismatch proves compositeness. A match at one width can mislead, as for $2047$ at width 11.

**A rotation can reveal a factor.** If $t=1$, write $U=S_d$. Then $(1+X^d)U=X^d+X^N$, so

$$
X^d(U_m+1)=U_m+X^N\pmod{X^m-1}.
$$

For $m\ge3$ coprime to $N$ there is exactly one rotation that works. If two did, some nonidentity rotation would fix $U_m+1$, hence also $(1+X^d)(U_m+1)=1+X^N$. A rotation can swap its two positions only when $m$ divides $2N$, impossible here. Combining rotations by the Chinese remainder theorem recovers $d$ when the product of widths exceeds it. Under the promise of a product of two distinct primes, exactly one prime is active. Without that promise the decoder only reports a verified proper divisor. A decoder failure has no primality implication.

**Enough matches prove primality.** Let $b$ be an upper bound on the number of prime factors counted with multiplicity. Let $T$ be the largest odd integer at most $b$. If $T=1$, the rotation argument shows that matching all pairwise coprime widths, each coprime to $N$, of product at least $N$ forces $d=1$. For larger $T$, select distinct odd primes $m\nmid N$ passing the following explicit rank check. In $\mathbb F_2[X]/(1+X+\cdots+X^{m-1})$ check that

$$
1,\quad f_r=(1+X^r)^{-1},\quad 1\le r\le (m-1)/2
$$

are linearly independent over $\mathbb F_2$. The inverse is the sum of $X^{ir}$ for odd $1\le i\le m-2$ since multiplication by $1+X^r$ gives all nonconstant powers. Gaussian elimination checks each width. Width 23 passes, 29 fails.

Here $S_d=1+(1+X^N)f_d$, and $1+X^N$ is invertible. Matching $S_1$ forces $\sum_d f_d=f_1$ since $t$ is odd. With $f_{-r}=1+f_r$, independence implies some $d\equiv\pm1\bmod m$. For a composite each $d=N/q^j$ exceeds 1 unless $N$ is a prime power. **For the prime-power case** $N=q^e$ with odd $e\ge3$, the list includes $d=1$. Cancel this term against the target. The largest remaining $d=q^{e-1}$ must be paired with another $q^i$ up to sign by independence. Thus $m$ divides $q^{2(e-1-i)}-1$ for some $1\le i<e-1$. This is again a factor in the product below. For either composite case all selected primes divide

$$
0<\prod_{d>1}(d^2-1)<N^{2T}.
$$

Consequently matching widths with product at least $N^{2T}$ prove primality. This is a sufficient stopping rule. It makes no assumption about how many widths will pass the rank check. The prototype limits its search and raises an error if it runs out. For $N=2^p-1$ with odd prime $p$, $q\mid N$ forces the order of 2 modulo $q$ to be $p$, hence $q\ge2p+1$. The implementation bounds $b$ by repeated division by $2p+1$ in that case and by 3 in general.

## A faster way to compute the folds

[The block implementation](parity_blocks.cpp) computes either sign of the square exactly for $a=-1$ and $\gcd(m,N)=1$. A full scan visits $(N-1)/2$ rows. For one fixed width the block method uses $O(m^2 N^{2/3}\log N)$ operations on integers of $O(\log N)$ bits. This saves an exponential factor in the bit length while retaining exponential work. For an input of 41,241,319 digits even $N^{2/3}$ is on the order of $10^{27{,}494{,}212}$. The code limits its input to $N\le 2^{50}$ and $m\le61$. The proof of the block count is independent of those implementation limits.

Write $x=c+j$ in blocks of length $L=\lfloor N^{1/3}\rfloor$. Choose the last continued fraction convergent $A/B$ to $2c/N$ with $B\le L$. It satisfies $|\delta|=|2cB-AN|\le N/L$ by the next denominator bound, or the approximation is exact. Write $Bc^2=CN+R$ with $0\le R<N$. With $Q(j)=R+\delta j+Bj^2$ and $\sigma=\pm1$,

$$
\left\lfloor\frac{\sigma x^2}{N}\right\rfloor
=\left\lfloor\frac{\sigma(C+Aj)+\lfloor\sigma Q(j)/N\rfloor}{B}\right\rfloor.
$$

Since $-N<Q(j)<3N$ and the quadratic changes direction at most once, the inner floor has only a bounded number of constant runs. Split at the turn and find the run boundaries by binary search. On each run and each class $j\bmod m$, the value $\sigma x^2\bmod m$ is fixed. For a target bucket $r$ we need the outer floor congruent to $v=(\sigma x^2-r)N^{-1}\bmod m$. For the numerator $z$ inside the outer floor, the exact indicator is

$$
\left\lfloor\frac{z+B(m-v)}{Bm}\right\rfloor-
\left\lfloor\frac{z+B(m-1-v)}{Bm}\right\rfloor .
$$

Sum these two linear floors on the progression using Euclidean division. In detail, remove the integer parts of slope and intercept. For $0\le s,b<d$ put $sn+b=hd+r$. Counting by levels in the rectangle gives
$\sum_{i=0}^{n-1}\lfloor(si+b)/d\rfloor=\sum_{i=0}^{h-1}\lfloor(di+r)/s\rfloor$ when $h>0$, with zero sum when $h=0$. The denominator decreases by the Euclidean algorithm. No distribution assumption enters. At width three, negation pairs nonzero residues in buckets $j$ and $(N-j)\bmod 3$. The fixed bucket cancels, so bucket zero determines both remaining bits.

## Two restrictions on shortcuts

1. At every primitive $N$th root $z$ in characteristic two, every $S_d(z)$ in the formula equals 1 by geometric summation. Their number is odd. Thus $U(z)=1$ for both primes and composites. Even exhaustive evaluation on the primitive roots loses the signal.
2. Suppose a linear scheme must combine arbitrary partial sums $x,y$ modulo $N$ and then report a one-hot bucket. Its flattening has rows $x$ and columns $(y,r)$ with entries $[r=((x+y)\bmod N)\bmod m]$. It has full rank $N$ over $\mathbb F_2$ if $m\nmid N$. Take the column for bucket zero at $y+1$ and add the column for bucket $m-1$ at $y$. All rows cancel except $x+y\equiv N-1\bmod N$, which contributes 1. This generates every unit vector. The argument concerns arbitrary sums. A shortcut exploiting the restricted square inputs is still possible.

## Experiments

[Direct parity scan](results/parity_scan.csv) uses the symmetry between positive and negative squares, storing half of the output. It uses no candidate factorization. [Eight direct bucket counts](results/parity_folds.csv) use only eight small masks. [The block runs](results/parity_blocks.csv) have an independent division-based audit. All native timings are single runs.

| $p$ | $2^p-1$ | Ones in the direct scan | Full rank |
|---:|---:|---:|:---:|
| 11 | 2,047 | 22 | No |
| 13 | 8,191 | 8,190 | Yes |
| 19 | 524,287 | 524,286 | Yes |
| 23 | 8,388,607 | 46 | No |
| 29 | 536,870,911 | 1,102 | No |
| 31 | 2,147,483,647 | 2,147,483,646 | Yes |

* [Full folded decisions](results/parity_proofs.csv) used only the exponent, a bound on the factor count, the multiplier and direct folds. Five primes and three composites were classified through $p=23$. For $p=19$ all 23 chosen widths through 97 were checked.
* [Decoding](results/parity_decoded.csv) returned 89, 178481 and 486737 for $p=11,23,29$ using three, six and seven coprime widths respectively. Each output was checked by division. The last is itself composite. Width 23 for $p=11$ was omitted from the decoder because it shares a factor with the candidate.
* The block implementation agreed with direct counting in 7,817 small cases, including nonsquarefree inputs. For $2^{31}-1$ its three-bucket projection took about 1.01 seconds for 832,359 blocks. For $2^{37}-1$ it took about 19 seconds and gave the prime pattern despite compositeness. For $2^{41}-1$ it rejected the candidate in about 135 seconds. Its mask had bits zero and one set, whereas the prime prediction was an empty mask. All 43 recorded block results passed the independent arithmetic audit. These projections are different tasks from computing every output or a complete proof.
* The practical bottleneck is getting the first few bucket bits without summing an exponential number of blocks. In the semiprime case an efficient exact method for arbitrary small coprime widths would also factor the input, by rotation recovery. This reduction gives no general complexity lower bound.

## Reproduce

From the project root, use Python 3 and the saved results. The second command runs the deterministic small proofs, decodes the projected words, then factors the small inputs separately to audit the results.

~~~sh
python3 -m unittest -q test_parity_tensor
python3 parity_study.py
~~~

To repeat the native experiments on macOS, use the following. These tools use C++17 and the standard library only. The final input at $p=41$ can take several minutes.

~~~sh
sh tools/build_parity.sh
build/parity_blocks check
build/parity_scan > results/parity_scan.csv
build/parity_folds > results/parity_folds.csv
python3 parity_study.py --blocks
~~~

