# Can a composite hide from a small multiplication table?

15 December 2026 · Round 23

**Result.** For an even base $x$ and $D\ge2$, $x^D+1$ is composite exactly when a certain rank-one multiplication table can satisfy a local carry rule with every cell strictly smaller than $x$ in magnitude. A related construction works for Mersenne numbers. It gives an exhaustive small-input test and a way to reject some composites early. The number of rows in the exhaustive search still grows exponentially.

I derived this from integer multiplication and counting. No literature search was made and no historical priority is claimed. Nothing here depends on a proposed proof of any conjecture. The search accepts the base and length, with optional work limits. The separate large demonstration uses a known factor.

## A check you can do by hand

Take $4097=8^4+1$. The search returned

$$
a=(2,-1,-1,1),\qquad b=(3,1,-3,-2),\qquad H=(0,0,-1,0).
$$

The table $T_{ij}=a_i b_j$ has one independent row direction.

| | 3 | 1 | −3 | −2 |
|---|---:|---:|---:|---:|
| 2 | 6 | 2 | −6 | −4 |
| −1 | −3 | −1 | 3 | 2 |
| −1 | −3 | −1 | 3 | 2 |
| 1 | 3 | 1 | −3 | −2 |

Add cells with the same $i+j$. Subtract any terms wrapping past the fourth column, since $8^4\equiv-1$ modulo 4097. This gives $(0,0,-8,1)$. The last two terms cancel when read in base eight. Both original numbers, $442$ and $-1205$, are nonzero and strictly smaller than 4097 in magnitude. Their product is $-130\cdot4097$. That is impossible for a prime.

## The cell threshold

Let $N=x^D+1$, $S(u)=(-u_{D-1},u_0,\ldots,u_{D-2})$ and $e_j$ be the unit row at index $j$. Use
$$
a*b=\sum_i a_i S^i b,\qquad A(x)=\sum_i a_i x^i.
$$
Thus $*$ multiplies coefficient rows with the formal rule $Z^D=-1$. The tensor contraction reads the signed sums of the table diagonals. Require two nonzero integer rows and an integer carry row with

$$
a*b=(xI-S)H. \tag{1}
$$

A row $c$ has the form $(xI-S)H$ exactly when $N$ divides $C(x)$. Evaluation gives $C(x)=NH_{D-1}$. Conversely set $H_{D-1}=C(x)/N$ and compute $H_{j-1}=xH_j-c_j$ down to $j=1$. The evaluation identity forces the remaining equation at index zero.

**The minimum possible largest absolute cell is exactly $x$ for a prime and at most $x-1$ for a composite.**

* For any input take $a=xe_0-e_1$ and $b=H=e_0$ to attain $x$. Below $x$, both nonzero rows have all digits bounded by $x-1$. The leading nonzero digit outweighs all lower digits together. Each evaluation is nonzero with magnitude at most $x^D-1$. Equation (1) implies $N\mid A(x)B(x)$, precluding a prime.
* For $N=qr$ with $q,r>1$, put $u=\lfloor q^{1/D}\rfloor$, $w=\lfloor r^{1/D}\rfloor$. More than $q$ words have digits in $[0,u]$. Two agree upon evaluation modulo $q$. Subtract them to obtain a nonzero $a$ of height at most $u$ with $q\mid A(x)$. Do the same for $r$ to get $b$. Then (1) holds. If $uw\ge x$, the product $u^Dw^D$ lies between $N-1$ and $N$. Equality to $N$ is impossible since $x^D+1$ is strictly between successive $D$th powers. Equality to $N-1$ would force $qr-u^Dw^D=1$. Increasing either positive factor of the latter product to reach $q,r>1$ increases the product by at least two in total. Thus $uw<x$.

This is an existence proof. The factors let us prove a table must be there without providing them to the search.

## A second bound that is easier to search

For the following algorithm $D\ge2$ is a power of two. Put $m=\lfloor\sqrt{x-1}\rfloor$. Among nonzero rows satisfying (1) and $\|b\|_\infty\le x/2$, the minimum of $\|a\|_\infty$ is **$x$ on primes and at most $m$ on composites**. This controls the two rows separately. It does not require their product of heights to be below $x$.

The prime case follows from the same digit argument and trivial table. On a composite, some odd divisor $1<q\le\sqrt N$ satisfies $q<x^{D/2}$ since $x^{D/2}$ is even and the next integer already exceeds $\sqrt N$. There are $(m+1)^D\ge x^{D/2}$ words in $[0,m]^D$. A collision gives $a$ as before.

To build the other row for the proof, take the inverse of $x^j$ modulo $q$, choose its representative between $-q/2$ and $q/2$, and divide by $q$ to obtain $v_j$. Then $v_0=1/q$ and $Sv\equiv xv$ componentwise modulo one, including the negative wrap. Consequently

$$
b=(xI-S)v,\qquad H=a*v
$$

are integral, the second because $a*v\equiv A(x)v\equiv0$ modulo one. The operators commute, so (1) holds. Also $b\ne0$ since $S$ preserves the largest absolute coordinate and $x>1$. The strict bound $|v_j|<1/2$ gives $|b_j|<(x+1)/2$ and $2|H_j|<\sum_i|a_i|$.

**Sparse version.** If $q<\sum_{j=0}^k\binom Dj$, use only binary words with at most $k$ ones. Then $a$ has at most $2k$ nonzeros, all $\pm1$, and $|H_j|<k$. A small divisor forces a table with very few active rows.

## Finding the table with no supplied divisor

[shadow_table.py](shadow_table.py) uses only integer arithmetic. For each permitted $a$, it builds $V,L$ with $L>0$ and $a*V=Le_0$. Multiply $a(Z)$ by $a(-Z)$, which deletes all odd positions, recurse in $Z^2$ at half the length, then unwind the products.

Here is why a nonzero input never gives a zero product. A row with even sum can be written as $(I-S)u$ for an integral $u$. The sum determines twice the last coordinate of $u$, then successive differences determine the rest. Repeatedly removing this factor from a nonzero row must stop. Modulo two, repeated squaring gives $(I-S)^D\equiv I-S^D\equiv0$, so indefinite removal would make every coordinate divisible by every power of two. Two odd-sum rows have odd-sum product modulo two. Reinserting the removed factors preserves a nonzero product since $Su=u$ implies $-u=S^D u=u$. At dimension one the recursion just returns a sign and an absolute value.

Two searches now become possible.

1. The first loops over small integer $H$. It recovers $z=V*H=Lv$, demands $2|z_j|<L$, then tests divisibility of $xz-Sz$ by $L$ coordinate by coordinate. The loop safely skips a pair if $|H_j|+|H_{j+D/2}|\ge\sum_{i<D/2}\max(|a_i|,|a_{i+D/2}|)$. Indeed the coefficients of $H_j\pm H_{j+D/2}$ come in pairs $u+w,u-w$ up to signs. Their absolute sum is $2\max(|u|,|w|)$ and each source coordinate has magnitude strictly below one half.
2. The second generates precisely the possible classes $z$ modulo $L$. Start with zero. For each rotation of $V$ translate the old set by its successive multiples until a multiple falls back into that set. This constructs all integer combinations of the rotations, exactly $V*H$ modulo $L$. Center the entries and omit the zero class and half ties. Centering preserves integrality of $a*z/L$ since $a*V=Le_0$. Test $xz-Sz$ as above and verify (1).

A nonzero source has nonzero $H$ by invertibility. Rotating $a$ alone, or the source alone, just rotates the corresponding result. Signed rotations include global negation. The search retains one representative per orbit. The first implementation uses $\lfloor\sqrt x\rfloor$ as an upper bound. The second uses the tighter $m$. Both bounds are one for the comparison below. A size guard raises an exception before an impractical search. Only an exhausted search with no table proves primality.

For $2^8+1$ both searched 410 first rows. The first visited 32,693,944 carry pairs and retained 7,598. The second generated the 7,598 directly, after removing symmetries and boundary cases. One run went from 24.888 s to 0.247 s. See the [timing](results/shadow_benchmark.csv) and [29 signed cases](results/shadow_signed.csv). All timings here compare research prototypes on this machine. Small examples that take seconds give no evidence of competitive primality testing.

## The Mersenne version

For $N=2^p-1$ with odd prime $p$, use positive wrap $S^p=I$ and $x=2$. Now (1) uses ordinary circular diagonal sums. Require both rows ternary and nonconstant. This excludes the all-zero and all-equal extreme rows. The evaluation proof works again, with $N=2^p-1$.

Let $h=(p+1)/2$. If composite, choose a prime divisor $q\le\sqrt N<2^h$. On **any** $h$ positions a collision of binary words gives a nonzero $a$ supported there. Use the same construction of $v,b,H$ with positive wrap. Here $B(2)=Nv_{p-1}$ has nonzero magnitude below $N/2$, so $b$ is nonconstant. [circular_table.py](circular_table.py) chooses consecutive positions, removes leading zeros and fixes the first sign. There are $3^{h-1}$ rows to exhaust.

### Contracting all positions onto one

For every multiplier $k=1,\ldots,p-1$ move the entry at $j$ to $kj$ modulo $p$. Multiply these copies by circular convolution. Every nonzero multiplier permutes the copies, so the result is constant away from index zero. Writing $B$ for the product excluding the original copy gives

$$
a*B=\ell e_0+c\mathbf1,\qquad L=|\ell|.
$$

Why is $L>0$? A nonconstant row whose sum is divisible by $p$ becomes a zero-sum row after subtracting a uniform integer row. Every zero-sum row is $(I-S)u$ by successive differences. Repeat on $u$. Uniform rows are killed by $I-S$, and $(I-S)^p\equiv0$ modulo $p$ by binomial expansion. Indefinite repetition would make every difference of the original entries divisible by every power of $p$. The procedure therefore reaches a row with sum nonzero modulo $p$. Products of these last rows still have sum nonzero modulo $p$, hence are nonconstant. Uniform terms in products stay uniform. Applying $I-S$ to a nonconstant row cannot give a constant since its sum is zero and its entries cannot all vanish. This proves the assertion.

The sum of $v$ is integral since $2v-Sv$ is integral. Subtract this sum from its first coordinate to get a zero-sum $v'$ in the same classes modulo one. Then $a*v'$ is an integer zero-sum row $(I-S)u$. Consequently $\ell v'=B*(I-S)u$. The first cyclic search generates all such classes by translating by the rotations of $B-SB$ modulo $L$. The sign of $\ell$ has no effect on this set.

For the projected search set $y=Lv$ modulo $L$. The entire row follows from $t=y_0$ since $y_{j-1}=2y_j$ modulo $L$. Only two scalar equations remain,

$$
(2^p-1)t\equiv A(2)t\equiv0\pmod L .
$$

The first closes the wrap. The second implies all coordinates of $a*y$ vanish since $Sy=2y$ modulo $L$. The code accumulates both coefficients modulo $L$ as it reads the digits.

If a composite forces a collision modulo $q$ then $q\mid L$ because $v_0=1/q$. Further, $2$ cycles with exact period $p$ modulo $q$ since $p$ is prime and $2\not\equiv1$. Multiplication by $2$ partitions the $q-1$ nonzero residues into cycles of that length. Thus $2p\mid q-1$. The forced source appears at
$$
t=L/q\le L/(2p+1),\qquad t\equiv L\pmod {2p}.
$$
Only this subgrid needs to be checked for existence. A success reconstructs the row and verifies every local equation. A skipped row or early limit without a witness returns **unfinished**.

| $p$ | Outcome of projected search | Rows visited | Scalars checked | Elapsed |
|---:|---|---:|---:|---:|
| 11 | Composite | 33 | 18 | 0.0008 s |
| 13 | Prime | 729 | 5,070 | 0.035 s |
| 17 | Prime | 6,561 | 2,332,204 | 0.747 s |
| 19 | Prime | 19,683 | 72,479,548 | 6.120 s |
| 23 | Composite | 87 | 25,023 | 0.011 s |
| 29 | Composite | 792 | 1,239,985 | 0.247 s |
| 37 | Composite | 747 | 546,903 | 0.321 s |

For $p=13$ the full-state version generated 3,332,424 nonzero points in 5.335 s. At $p=23$ it encountered $L=609731$ above the configured 200,000 limit and stopped. The projected version found $A(2)=1-2^4-2^5=-47$. For 29 and 37 it skipped 221 and 419 expensive rows respectively. A single valid table settles either case. See [all runs and the actual rows](results/shadow_circular.csv).

**Where factor information returns.** Every nonzero successful $t/L$ has reduced denominator $s>1$ dividing both $N$ and $A(2)$. Since $0<|A(2)|<N$, this reveals a proper divisor. The construction derives the search from table constraints but cannot claim to have escaped the difficulty of finding divisors. A prime search with this row order takes $3^{(p-1)/2}$ rows even before counting the scalar work.

## Can one tensor prove all the exclusions together?

This is the most useful obstacle I found. Take the whole digit box used for the collision argument. For the signed family let $h=D$, $M=\lceil\sqrt{x}\rceil$ and use the alphabet $0,\ldots,M-1$. For Mersenne inputs use $h=(p+1)/2$, $x=M=2$. Write $U=\sum_{i<h}u_i x^i$ and similarly $W$ for a second word $w$.

Seek a single tensor $F$ indexed by the $h$ digit pairs $(u_i,w_i)$, satisfying every entry of

$$
(U-W)F(u,w) \equiv 1-\prod_{i<h}[u_i=w_i] \pmod N. \tag{2}
$$

A prime permits the inverse of every nonzero difference, so a solution exists. Conversely a composite forces a collision modulo its small divisor, making (2) impossible there. For 2047, the words giving 46 and zero already do this since 23 divides both 46 and 2047. Equation (2) is an exact primality criterion for these families. It has exponentially many entries.

**Rank bound.** Over the field of residues for a prime $N$, split the paired positions in any way into $k$ and $h-k$ positions with $1\le k\le h/2$. Every solution of (2), even with arbitrary diagonal entries, has matrix rank at least $M^k$ across that split.

* On the smaller side set the second digits to zero and take all $n=M^k$ first words. Their contributions to $U-W$ are distinct values $X_i$.
* On the other side take $n-1$ different positive first words with zero second word. For one more column take a zero first word and a single one in the second word at the smallest position $j$ of this side. These contributions $Y_l$ are distinct even modulo $N$. Their span from the smallest to largest is at most $x^h$ because every positive contribution is at most $x^h-x^j$. Here $x^h<N$ in both families.
* None of the cross sums $X_i+Y_l$ vanish modulo $N$. Each represents the difference of two distinct words of magnitude below $N$. The corresponding square submatrix is therefore forced to equal $1/(X_i+Y_l)$.
* A row relation with coefficients $c_i$ would make $\sum_i c_i\prod_{r\ne i}(Y+X_r)$ vanish at all $n$ distinct $Y_l$. Its degree is below $n$ so it vanishes identically. Evaluating at $-X_i$ forces each $c_i=0$.

In particular a sum of $R$ terms, each separating the two halves, must have $R\ge M^{\lfloor h/2\rfloor}$ on a balanced cut. A chain passing only $R$ scalar channels across that cut has the same limitation. For an illustrative exponent of 136,279,841 a prime would require at least $2^{34,069,960}$ channels in this model. This is a bound on **representing the simultaneous inverses in separated form**. It places no such bound on solving a decision problem or on a general arithmetic circuit.

[table_rank.py](table_rank.py) found all scalar inverses by direct enumeration on small examples and checked an explicit square minor for every nontrivial paired split up to swapping sides. The bound held on all 127 splits for $2^8+1$ and all 63 for $2^{13}-1$. On 4097 and 2047 the code instead found unsatisfiable entries. See [the rank checks](results/shadow_rank.csv).

**The next question.** Can one certify a single aggregate of the differences without recovering their individual inverses? A product over unordered pairs is a unit exactly when (2) is solvable, so it is a precise target. Expanding that product still costs exponentially many terms. With consecutive binary positions even removing all duplicate differences leaves every integer from 1 through $2^h-1$. A useful next construction needs additional identities among those terms. The rank proof alone says nothing about computing this one aggregate.

## A 41,149,829-digit composite as a checker test

Use $x=6,469,693,230$, $D=4,194,304$. The **builder uses the previously known divisor** $q=247,274,277,961,729$ of $x^D+1$. The checker gets only the three nonzero positions after index zero and a row of $D$ signed integers. The program fixes $x,D$ internally.

For each $1\le r<D$ the builder forms $(1+x^r)^{2D}$ modulo $q$. A repeated value suggests two sums differing by a rotation. The builder explicitly tests the rotated equality before accepting. It found

$$
1+x^{7145}\equiv x^{442363}(1+x^{5852})\pmod q.
$$

Thus $a$ has coefficients $+1,+1,-1,-1$ at $0,7145,442363,448215$. Four is minimal for a nonzero ternary relation **modulo this $q$**. The order of $x$ is $2D$ since $x^D=-1$ and $2D$ is a power of two. This rules out weight one or two. For a three-term relation, absorb each minus sign by adding $D$ to its exponent. Divide through by one power. Two terms would give $1+x^r$ equal to a signed power of $x$, forcing the displayed tag to be one. Swapping the two terms lets us take $1\le r<D$. The builder checked every such tag and found no ones.

The builder makes the second row using the centered fractions from the proof. For each index the checker reads four signed digits to produce $C_j=(a*b)_j$. Since $|H_j|<2$, rounding $C_j/x$ recovers the only possible carry. The checker verifies $|H_j|\le1$ and the exact equation $C_j=xH_j-H_{j-1}$ including negative wrap, as well as row bounds and nonzero conditions.

* The implied table contains 17,592,186,044,416 cells. The checker uses 4,194,304 local equations. The file is 32 MiB plus 24 bytes, with native signed 64-bit integers.
* The maximum absolute digit was 3,234,844,723. The counts for carries $-1,0,+1$ were 698,576, 2,797,482 and 698,246.
* The [saved run](results/shadow_record.csv) took 8.28 ms to read and bound the data and 6.63 ms to verify the equations. This excludes construction and is a single local timing. The test suite changes one bit and checks rejection. Directly checking the supplied divisor needs only 22 small modular squarings.

The example demonstrates local verification at the target size. It supplies no new record or evidence of faster discovery.

## Reproduce

Python uses only the standard library for this round. From the project root run

```sh
python3 shadow_study.py
python3 shadow_study.py benchmark
python3 shadow_study.py circular
python3 table_rank.py
mkdir -p build
c++ -O3 -std=c++17 shadow_record.cpp -o build/shadow_record
build/shadow_record build build/table.bin
build/shadow_record check build/table.bin
python3 -m unittest -q test_shadow_table
```

The optional C++ example requires a compiler with signed 128-bit arithmetic. On the project Mac the repository build command for that step is `sh tools/weights_compile.sh shadow_record.cpp shadow_record`. The archive contains the generator and measured CSV files. The binary certificate can be regenerated locally. The complete project test suite ran 179 tests successfully on a clean build, including 13 checks in this round.
