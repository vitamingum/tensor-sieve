# Can binary search skip the Lucas rungs?

15 December 2026 · [Bisection](rung_search.py) · [Partial square](carry_window.cpp) · [Tests](test_rung_search.py)

**We can bisect the location of a factor.** A first test still has to generate the rungs it asks about. For our original candidate, a long interval even has a provably constant answer to the factor question. The candidate remains unclassified. These are working mathematical arguments with no external review, formal verification or claim of priority.

## 1. A yes-or-no question that stays yes

Use the minus candidate and its [certified seed](GENERATOR.md#why-exactly-the-primes-survive)
$$
N=9\cdot2^n-1,\quad n=136279843,\quad x_0=345946302,\quad
x_{j+1}=x_j^2-2\pmod N.
$$
The primality condition is $x_{n-2}=0$. A prime then follows the path $0,-2,2,2,\ldots$ and first reaches 2 at rung $n$. The condition $x_j=0$ is temporary. The condition $x_j=2$ is permanent.

We can do better for factoring. Ask whether $G_j=\gcd(N,x_j-2)$ exceeds 1. This asks whether the ladder reaches 2 **modulo at least one prime divisor**. Once yes, always yes. Indeed,
$$
 x_{j+1}-2=(x_j-2)(x_j+2)\pmod N,\qquad
 G_{j+1}=G_j\gcd(N,x_j+2).
$$
The two factors differ by 4 and $N$ is odd, so their parts supported on $N$ are coprime. This also prevents further growth at a prime already found. Every proper nontrivial $G_j$ is an explicit factor. For this seed even $G_j=N$ before $n$ rules out primality.

Binary search with a sentinel at $n+1$ makes **28 queries** if the first hit is at $n$ or there is no hit. The first query asks for $x_{68139921}$. Starting from $x_0$ costs 68,139,921 ordinary squarings for that query alone. In either case, reusing earlier computed rungs still reaches $x_n$, two steps beyond the direct zero test. If the sole goal is to ask whether a factor has appeared by a chosen rung, one GCD at that rung suffices. Bisection helps locate the first occurrence when checkpoints are available.

## 2. A long interval with exactly the same answer

For the stated candidate and seed, put $R=34074090$. Then
$$
\boxed{G_{R-1}=G_R=\cdots=G_{n-1}.}
$$
If composite, the equality extends through $G_n$. If prime, $G_{n-1}=1$ and $G_n=N$. The 102,205,753 transitions inside the displayed interval cannot tell us where to look next using this GCD. The Lucas residues themselves can still change at every rung.

**Proof.** Suppose an odd prime $q\mid N$ first divides $x_j-2$ at $j\ge R$. Over a splitting field of $Z^2-x_0 Z+1$ modulo $q$, let $z$ be either root. We have $x_i=z^{2^i}+z^{-2^i}$. A trace of 2 is equivalent to $z^{2^i}=1$ since $(z^{2^i}-1)^2=0$ in a field. Thus $z$ has order exactly $2^j$. Frobenius fixes or inverts $z$, giving $q\equiv\pm1\bmod 2^j$.

The [minus-side divisor lemma](GENERATOR.md#minus-side-divisor-lemma) excludes a proper divisor $\pm1\bmod 2^R$. Its [integer parameters](quarter_proth.py) are $b=4,M=16517,L=8255,J=4128$, satisfying $3R\le n$, $M\ge bJ+3$ and $2^M>J+1$. The number $9\cdot2^n$ is neither a square nor a cube, by the odd exponent of 2 and the exponent 2 of 3. Hence a new factor at such a rung forces $q=N$. For a prime the seed first hits 2 at $n$, as above. Together with the coprime growth relation this proves the claim.

An independent weaker bound follows without the earlier descent. A proper divisor $q\equiv\pm1\bmod 2^j$ with $j\le n$ has cofactor $\mp1\bmod 2^j$. Both exceed 1, hence $N\ge 2^{2j}-1$. This already forbids new proper factors for $j\ge\lceil(n+4)/2\rceil$.

**What remains open.** With a different starting value, a new hit at $R$ itself would prove primality by the same order argument. A prime has such a starting value, for example $x_{n-R}$. Producing it this way requires 102,205,753 prefix steps. A useful recursive construction would produce that witness or decide the last change without those steps.

## 3. Experiments on the actual and smaller candidates

* [Small ladder replay](results/rung_bisection.csv) used the earlier 768 prime-length fixtures with varying $k$ and seed $V_k(9)$. The 24 primes first hit at $n$. Of the 744 composites, 424 never hit through $n$. The other 320 gave proper factors, with first-hit counts 176, 12, 52, 19, 42, 17 and 2 at rungs 0 through 6. A **single** check at rung 6 also exposed all 320. Trial division through 10,000 caught 601 composites including all 320. The results give no measured advantage on previously sieved candidates. The GCD invariance proof above concerns the original fixed candidate.
* On those 24 primes, bisection with stored queried states took 181 queries and 3,822 Lucas steps versus 3,774 steps for the direct zero tests. On the 424 misses the counts were 3,479 queries and 114,772 steps versus 113,924. On the 320 early hits they were 2,371 queries and 82,205 steps versus 84,670. These are operation counts after seed construction. They exclude GCD costs.
* [The real candidate at rung 20](results/rung_probe.csv) gave $G_{20}=1$, excluding hits through that rung only. The [integer check](rung_probe.cpp) uses $V_m(9)^2-4=77U_m(9)^2$, where $U_0=0,U_1=1,U_{m+2}=9U_{m+1}-U_m$. This follows by squaring the sum and difference of the two characteristic powers. Take $m=9\cdot2^{19}$. Then $x_{20}-2\equiv77U_m^2\pmod N$ and $\gcd(N,77)=1$. The 14,871,937-bit $U_m$ suffices to check for any hit by reducing $9\cdot2^n-1$ modulo it. The code also checks the GCD of the full square. The method doubles the approximate bit count of $U_m$ at every next rung.

## 4. Testing whether the carry can be reused

The [terminal filter](ENDPOINT.md) checks a particular target. Applying the final one-step check repeatedly would have discarded all 24 primes in the small sample prematurely. For $n=343,k=9$, the real state three steps from zero and a different input have exactly the same ordinary check word, 17827908430310557754. One reaches zero after three steps and the other does not. The [test](test_rung_search.py) reconstructs both inputs.

We also tried computing **the exact low 64 bits of the next state**. Use the signed multiplication tensor and notation of [the native check](ENDPOINT.md#3-directly-on-the-transform-digits), with $M=N+1$, $D=2^\ell$ and $16\le n/D<17$. For its raw cyclic square coefficients $c_i$, write
$$
 S=\sum_{i=0}^{D-1}c_iB_i-2,\quad g=-S\bmod 2^{64},\quad Q=\lfloor S/N\rfloor.
$$
The old check already computes $g$. Since $N\equiv-1\bmod 2^{64}$, the canonical output $S-QN$ ends in $Q-g$ modulo $2^{64}$.

We can enclose $Q$ using four more coefficients. Put
$$
 T=\lfloor4n/D\rfloor,\quad
 P=\sum_{h=1}^4 c_{D-h}2^{T-\lfloor hn/D\rfloor},\quad
 C=6(D+16)2^{32},\quad L=\lfloor C/65535\rfloor+2.
$$
Indeed $B_{D-h}/M=2^{-\lfloor hn/D\rfloor}$ for the four positions. The omitted sum has magnitude at most $CB_{D-4}/65535$ by the minimum radix and $|c_i|\le C$. At scale $2^T/M$ this costs at most $C/65535$. The subtracted 2 and replacement of $M$ by $N$ together cost less than 1 since $|S|/N\le C/65535+2$, $T\le67$, $D\le 2^{23}$ and $n\ge256$. Thus
$$
 \lfloor(P-L)/2^T\rfloor\le Q\le\lfloor(P+L)/2^T\rfloor.
$$
When both bounds agree the word is exact. Otherwise the code reports ambiguity and the full square can resolve it. A binary search on the carry alone has at most two choices here. It still needs information from the omitted columns to distinguish them.

[The benchmark](results/rung_window.csv) used alternating order on an Apple M4 with data already in the native layout. On 18 dense random cases at full width, all 18 low words resolved and matched GMP. The median was 3.734 ms versus 30.046 ms to produce **all** digits by the exact transform. Setup, conversion and reference checks were excluded. Eight of 12 special cases at this width remained ambiguous, including 0 and 2. The smaller width had 208 resolved dense cases and eight ambiguous special cases. The 8.05× ratio for different amounts of output is not an acceleration of a complete iteration.

## 5. An exact collision even after resolving the carry

At the actual width, take $C_0=3\cdot2^{(n-1)/2}$ and $D_0=3\cdot2^{(n+1)/4+8}$. These two artificial inputs have [identical initial checks and unambiguous carries](results/rung_pair.csv).

| Starting value | Low 64 bits now | After one step | After two steps |
|---|---:|---:|---:|
| $C_0+2$ | 2 | 2 | 12 |
| $C_0+2+D_0$ | 2 | 2 | 77,314,129,932 |

Both starting inputs give the same check words in both layouts and the same exact mixed carry $-2$. One more application of a function of just those summaries could not give both answers.

The values can also be checked symbolically. Write $d=0$ or $D_0$, $a=2d+4$, $b=d^2+4d+2$. The first step gives $M/2+aC_0+b$. Squaring it and subtracting 2 gives, modulo $N$,
$$
 M/4+aC_0+b+a^2/2+2abC_0+b^2-2.
$$
Replace the terms $4C_0d^3$, $24C_0d^2$ and $d^4$ by their quotients by $M$ since these are multiples of $M\equiv1\bmod N$. The result is canonical. For example at the tested widths $n\ge343$ each remaining term apart from $M/4$ is smaller in magnitude than $2^{3n/4+40}$ and their sum in magnitude is less than $M/4$. For nonzero $d$, $C_0d^2/M=3\cdot2^{16}$ and $d^4/M=9\cdot2^{33}$. The difference in low words is $72\cdot2^{16}+9\cdot2^{33}$.

[Longer histories](results/rung_history.csv) used the true seed and a second input offset by $9\cdot2^{64}$. Both checks agreed at rungs 0 through 19 and changed relative to one another at rung 20. The actual low words agreed through rung 20 and differed at 21. These examples exclude a general update from the specified summaries. Other tensor invariants and a method exploiting only the fixed seed remain open.

## Reproduction

On the tested Mac with GMP installed, run the following from the project directory. The C++ programs write fresh runs into the build directory.

```sh
sh tools/build_cpu.sh
build/carry_window results/weight_fields.csv build/history.csv build/window.csv build/pair.csv
build/rung_probe
python3 rung_search.py
python3 -m unittest -q
```
