# Two candidates, one fixed trace

Round 26 · 15 December 2026

**What works.** One integer $k\ge1$ creates two candidates and supplies their shared starting value directly. A single calculation returns the product of exactly those neighbors that are prime. It can return 1. There is no promise either neighbor is prime at generation time.

**What remains expensive.** This construction changes the candidate family to get rid of the witness-generation prefix. For the fixed family, checking the witness still takes $6k+1$ modular squarings, almost the bit length of one candidate. A joint check uses a modulus twice as wide. It was slower than checking separately on the larger examples. The construction has not established a record, an order-of-magnitude speedup or historical priority. No literature search was made.

## Run the one-parameter generator

For $k\ge1$ let

$$
h=6k+3,\quad t=9\cdot 2^h,\quad N_-=t-1,\quad N_+=t+1,\quad C=t^2-1.
$$

Every member of the family uses **the same rational starting value**

$$
W=-8483805110/10604499373\pmod C .
$$

Division here means multiplication by the denominator's inverse modulo $C$. Set $f(x)=x^2-2$. Compute $G=\gcd(f^{\circ(h-2)}(W),C)$, reducing modulo $C$ throughout.

| Value of $G$ | Prime output |
|---|---|
| $1$ | Neither |
| $N_-$ | Lower only |
| $N_+$ | Upper only |
| $C$ | Both |

For example, run the following using standard Python.

```sh
python3 paired_generator.py --k 10
```

This gives $83{,}010{,}348{,}331{,}692{,}982{,}271$ and $83{,}010{,}348{,}331{,}692{,}982{,}273$, both prime. The [first hundred parameters](results/paired_fixed.csv) produced 92 empty outputs, seven single primes and one pair.

The larger family accepts a center $t=j2^h$, where $h\ge3$, $j$ is odd, $1\le j\le 2^h-3$ and $t\equiv\pm6\pmod{13}$. Its trace depends only on $j$. The Python command accepts the actual center or its two components. These examples return the pair 2111 and 2113, then a pair with 314 decimal digits each.

```sh
python3 paired_generator.py 2112
python3 paired_generator.py --parts 1024 388737
```

## Derivation

Write $H=2^h$ and work with pairs $a+bi$ under $i^2=-1$. Put

$$
z=3+2i,\qquad u=\frac{z}{\bar z}=\frac{5+12i}{13},\qquad
W_j=u^j+u^{-j}=\frac{2\operatorname{Re}((5+12i)^j)}{13^j}.
$$

The two candidates are $t+s$, $s\in\{-1,1\}$. They are 5 and 7, or 6 and 8, modulo 13. Thus the denominator is a unit for each and for their product. The fixed family works because $2^6\equiv-1\pmod{13}$ and $9\cdot2^3\equiv7\pmod{13}$. Substituting $j=9$ gives the fixed fraction above.

The tensor has $h$ binary axes. Each entry chooses one value from each pair $(1,(u^j)^{2^r})$ and multiplies the choices, for $0\le r<h$. This represents powers zero through $H-1$ of $u^j$. If $v=u^j$ then $f(v+v^{-1})=v^2+v^{-2}$. Consequently the final trace vanishes exactly when $v^{H/2}=-1$. This forces all $H$ entries to stay distinct modulo a prime divisor. Only the trace is computed.

### Every prime neighbor passes

Suppose $Q=t+s$ is prime. First, $13^{(Q-1)/2}=-1$ modulo $Q$. Here are the elementary details. For $m=(Q-1)/2$, multiply $1,\ldots,m$ by 13 and take signed residues between $-m$ and $m$. Their absolute values are a permutation of $1,\ldots,m$. Multiplying gives $13^m=(-1)^e$ modulo $Q$, where $e$ counts negative signs. The parity of $e$ equals the parity of $\sum_{a=1}^m\lfloor13a/Q\rfloor$. Indeed, replacing ordinary positive residues by absolute signed residues changes the sum by an odd number at each negative sign, and 13 and $Q$ are odd.

Counting the integer pairs $1\le a\le m$, $1\le b\le6$ on the two sides of $13a=Qb$ gives

$$
\sum_{a=1}^m\lfloor13a/Q\rfloor+\sum_{b=1}^6\lfloor Qb/13\rfloor=6m.
$$

There are no points of equality. The second sum has parity depending only on $Q$ modulo 26. For the possible representatives $5,7,19,21$ the sums are $5,9,27,31$, all odd.

Since $Q\equiv s\pmod4$, binomial expansion in the pair ring gives $z^Q=3+2si$. If $s=1$ then $z^{Q-1}=1$, and if $s=-1$ then $z^{Q+1}=13$. Using $u=z^2/13$ gives in both cases

$$
u^{(Q-s)/2}=z^{Q-s}/13^{(Q-s)/2}=-1.
$$

Now $Q-s=jH$, so the shared trace is zero after $h-2$ steps modulo every prime neighbor.

### No prime factor of a composite neighbor can pass

Let $q$ be any prime divisor of a neighbor such that the final trace vanishes modulo $q$. Then $v=u^j$ has exact order $H$ modulo $q$ because its halfway power is $-1$. For every odd $q\ne13$, raising $i$ to the $q$th power sends it to $i$ or $-i$, and conjugation sends $v$ to $v^{-1}$. Therefore $v^q=v$ or $v^{-1}$, so $q\equiv\pm1\pmod H$.

The cofactor $(t+s)/q$ must also be $\pm1$ modulo $H$. If the cofactor exceeds one, both factors are at least $H-1$. This contradicts

$$
t+s\le(H-3)H+1<(H-1)^2 .
$$

Thus $q$ must equal the whole candidate. This rules out partial factors as well as composite neighbors passing the test. The neighbors are coprime because they are odd and differ by two. The four possible outputs follow.

## What was run

The wider scan used the first eligible odd multiples $j$ of three with $j\le9{,}000{,}000$, in increasing order at each height, after rejecting either neighbor with a factor through 50,000. The [raw measurements](results/paired_scan.csv) compare one trace modulo $C$ with two traces modulo $N_-$ and $N_+$ separately in the same native C++ program. The order alternates. Timings include seed construction and the verdict, and exclude the initial sieve, output and second check. The mask uses bit 1 for the lower candidate and bit 2 for the upper.

| $h$ | Pairs tested | Prime outputs | Twin pairs | Joint median | Separate median |
|---:|---:|---:|---:|---:|---:|
| 128 | 5,000 | 1,853 | 188 | 0.0159 ms | 0.0209 ms |
| 256 | 2,000 | 431 | 24 | 0.0431 ms | 0.0479 ms |
| 512 | 1,000 | 95 | 1 | 0.167 ms | 0.150 ms |
| 1,024 | 300 | 12 | 1 | 0.894 ms | 0.628 ms |
| 2,048 | 200 | 6 | 0 | 5.28 ms | 3.51 ms |
| 4,096 | 180 | 4 | 0 | 32.37 ms | 21.07 ms |

Both paths agreed on all 8,680 pairs. For each of the [2,401 prime outputs](results/paired_primes.csv), the Python audit found a separate integer $a$ from 2 through 5 with $\gcd(a^2+1,N)=1$ and $\operatorname{Re}((a+i)^{jH/2})=0$ modulo the candidate. Dividing by the conjugate gives the same forced order for $((a+i)/(a-i))^j$. This checks the outputs with different bases and arithmetic. Both checks use the order argument above. They do not constitute independent peer review. The two largest outputs by digit count were $150477\cdot2^{4096}+1$ and $154845\cdot2^{4096}-1$, each with 1,239 digits.

## Record-scale candidates are unclassified

I screened 32 consecutive $k$ starting at 22,833,364, then the next six pairs that survived a preliminary screen through 50,000. The [screen](results/paired_screen.csv) examined all 50,847,534 primes through one billion. A zero factor field means the screen found no divisor in its range. Two pairs survived on both sides, $k=22{,}833{,}448$ and $k=22{,}833{,}508$. This does not prove primality.

I materialized the first pair, $9\cdot 2^{137000691}\pm1$, as two decimal files of **41,241,319 digits each**. Both were parsed back into integers and checked for exact equality with the defining formula. The separate decimal archive contains the numbers, SHA-256 checksums and status. The [record packet](results/paired_record.csv) is a compact exact representation of the same candidates and a checkpoint.

Four of the 137,000,689 steps ran on the full product modulus. At each step, the result was checked against a rational recurrence $a'=a^2-2b^2$, $b'=b^2$, starting from the fixed numerator and denominator. For the saved checkpoint the exact residue is

$$
(\text{checkpoint_num}+\text{checkpoint_lift}\cdot C)/\text{checkpoint_den}.
$$

These four steps including arithmetic checks took 15.11 seconds locally. Another 137,000,685 steps remain. The early checks validate arithmetic and do not predict the final verdict. No long-running proof job is active.

## Reproduce

The Python generator and certificate checks use the standard library. Run from the extracted project directory.

```sh
python3 paired_generator.py --k 10
python3 paired_generator.py --k 22833448 --prepare
python3 -m unittest -q test_paired_generator
python3 paired_study.py audit
```

The `--prepare` option prints the candidate definition and trace without launching the full check. The native scan is for small and medium cases. It has a height guard of 50,000. For the optional C++17 programs, use GMP with its C++ library. On the project Mac run

```sh
sh tools/weights_compile.sh paired_search.cpp paired_search
sh tools/weights_compile.sh paired_screen.cpp paired_screen
sh tools/weights_compile.sh paired_record.cpp paired_record
python3 paired_study.py scan
python3 paired_study.py export
```

On other systems with GMP on the normal search path, create a build directory and compile each program using `c++ -O3 -std=c++17 paired_search.cpp -lgmpxx -lgmp -o build/paired_search` and the corresponding other two names. The export step generates about 83 MB of uncompressed decimal data and a compressed archive. The scan and export commands regenerate their result files.
