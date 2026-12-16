# How far can the fixed seed be projected cheaply?

15 December 2026 · Research draft · [Trace code](tail_projection.py) · [Sieve](orbit_sieve.cpp) · [Independent replay](orbit_audit.py)

**Two different answers.** For the [constant-seed generator](GENERATOR.md) I can save exactly one final squaring by a direct identity. I found an obstruction to getting the next trace by a sparse formula, even inside a rank-one tensor projector. In a separate experiment, grouping exponents gave a practical speed improvement for small-factor screening. Neither result establishes a large speedup for the primality test.

## 1. One exact step, and which step it is

Let $n=30t+13$, $t\ge0$, $N=9\cdot2^n-1$, $w=345946302$, $F_0(X)=X$ and $F_{i+1}=F_i^2-2$. The [signed generator proof](GENERATOR.md#why-exactly-the-primes-survive) gives $N$ prime exactly when $F_{n-2}(w)=0\bmod N$. Put $a=3\cdot2^{(n+1)/2}$. Since $a^2=2(N+1)$,
$$
\boxed{N\ \text{prime}\quad\Longleftrightarrow\quad F_{n-3}(w)\equiv a \ \text{or}\ -a\bmod N .}
$$
For a prime the two roots are the only choices. Conversely either equality gives the old test, including over a composite ring. This avoids assuming that every square root modulo a composite is a global choice of sign. The [100 controls](results/tail_controls.csv) give the positive sign at $n=13$ and the negative sign at $n=43,343$. The other 97 fail both tests. It would be incorrect to fix one sign for all inputs.

At $n=136279843$ the square count falls from 136,279,841 to 136,279,840. The 102,205,753 steps needed by our previous producer to reach its short witness all remain. This is a count of dependent squares, without a speed claim for the final comparisons.

## 2. A quartic inside every rank-one trace projector

The obstacle occurs one step farther back, where $F_2(Y)=Y^4-4Y^2+2$ must vanish. It also appears as one coefficient of the multiplication tensor at **any** depth $j\ge2$.

Let $d=2^j$ and $A=(\mathbb Z/N)[X]/F_j$. Suppose multiplication by an idempotent $P$ has free image of rank one. Write the element in the monic trace basis
$$
P=c_0+\sum_{i=1}^{d-1} c_i V_i(X),\qquad V_0=2,\quad V_1=X,\quad V_{i+1}=XV_i-V_{i-1}.
$$
On this free line multiplication by $X$ is a scalar $u$ with $F_j(u)=0$. The ordinary matrix trace of multiplication by $P$ is 1. For $1\le i<d$, the trace of multiplication by $V_i P$ is $V_i(u)$. These statements hold over the ring since the idempotent splits off its image, or by writing it as a column times a row with reverse product 1.

The trace of multiplication by $V_i$ is zero for $0<i<2d$. Over the complex numbers its value is the sum of the $i$th powers of all primitive $4d$th roots, which vanishes in this range by a geometric sum. This is an integer identity and reduces modulo $N$. Since $V_i V_l=V_{i+l}+V_{|i-l|}$, we obtain $dc_0=1$ and $2dc_i=V_i(u)$. In particular,
$$
\boxed{Y=2c_{d/4}/c_0=V_{d/4}(u)=F_{j-2}(u),\qquad F_2(Y)=0\bmod N.}
$$
The ratio survives multiplication of the projector by any unit. The [matrix checks](test_orbit.py) reconstruct it from the coefficients of actual idempotents, including one over a product of two different primes. A projector represented by a dense circuit can still have a complicated coefficient. This result concerns methods that make the coefficient itself cheap to express.

## 3. A restriction on short formulas, including composite exponents

The earlier [Mersenne argument](EXPONENT.md#5-what-direct-formulas-can-be-ruled-out) used the exact wrap $2^p=1$ and a prime exponent. Neither is available here. In fact $136279843=7\cdot37^2\cdot14221$. The replacement is a positive radical that reduces to 1 modulo the candidate.

**Claim.** Let $n$ be positive and odd, $N=9\cdot2^n-1$. Use any $t$ shifts $x_i=2^{e_i}$, $0\le e_i<n$. Take integer polynomials $A,B$ in these shifts of total degree at most $D\ge1$. Their sums of absolute coefficients are at most $U,V$ respectively, and $B(x)$ must be a unit modulo $N$. Choose an integer $C$ with $2^C\ge U^4+4U^2V^2+2V^4$. Then $A(x)/B(x)$ cannot be a root of $F_2$ modulo $N$ if
$$
\boxed{\quad(C+13D)(8D)^t<n.\quad}
$$
The bound applies to the displayed ratio in §2 after counting any coefficient multiplier. It does not exclude arbitrary low-rank tensor representations, general circuits, or a dense witness produced by a short computation.

### Proof

Use the lattice of $(k,r_1,\ldots,r_t)$ with $r_i\equiv ke_i\bmod n$, of determinant $n^t$. Put $S=\max(0,r_i)-\min(0,r_i)$ over all coordinates including zero. The open centrally symmetric convex body
$$
(C+13D)|k|+4D S<n
$$
has volume $2n^{t+1}/((C+13D)(4D)^t)$. Indeed the section $S<R$ has volume $(t+1)R^t$ by grouping according to the smallest coordinate, then integrating in $k$. By hypothesis the half-sized body has volume greater than $n^t$. Reducing it into one fundamental parallelepiped produces two different points with the same image. Their difference is a nonzero lattice vector in the original body. This is the volume proof of Minkowski's theorem. The case $k=0$ is impossible since then $r_i$ are multiples of $n$ and $S<n$. Change sign to take $k>0$. Write $ke_i=r_i+nm_i$ with $0\le m_i\le k$, using $|r_i|<n$.

Put $M=9\cdot2^n$, $\theta=M^{1/k}>0$, $K=\mathbb Q(\theta)$. The field degree is $k$ even when $k$ shares factors with $n$. Indeed if the degree is $b$, taking the norm of $\theta^k=M$ shows that $k$ divides both $nb$ and $2b$ by the valuations at 2 and 3. Oddness of $n$ gives $k\mid b$ and $b\le k$.

The field contains no root of $F_2$. All four roots are real and this polynomial is Eisenstein at 2. In $K$ an element with all conjugates real, written $\sum_{i<k}a_i\theta^i$ with rational coefficients, has real Fourier values at all $\theta\zeta_k^h$. Fourier inversion forces $a_i\theta^i=a_{k-i}\theta^{k-i}$ for $0<i<k$. Linear independence allows only the constant and, for even $k$, the middle term. Such an element has degree at most two.

In $\mathbb Z[1/6,\theta]$ substitute
$$
\xi_i=2^{e_i}\theta^{-m_i},\qquad \xi_i^k=2^{r_i}9^{-m_i}.
$$
The map $\theta\mapsto1$ into $\mathbb Z/N$ is well-defined because $M\equiv1$ and $N$ is coprime to 6. It takes $\xi_i$ to $x_i$, so $B(\xi)\ne0$. The element
$$
W=A(\xi)^4-4A(\xi)^2 B(\xi)^2+2B(\xi)^4
$$
is nonzero by the field argument. If the modular equation held, its norm would be zero modulo $N$ in $\mathbb Z[1/6]$. For example, the matrix of multiplication by $W$ reduces to a matrix killed on the left by the evaluation row $(1,\ldots,1)$, which is unimodular, so its determinant vanishes.

Let $r_-=\min(0,r_i), r_+=\max(0,r_i), h=\max(0,m_i)$. The rational number
$$
Z=2^{-4D r_-}9^{4D h}\operatorname{Norm}_{K/\mathbb Q}(W)
$$
is integral. To see this, multiply each of the $k$ conjugate factors by the same positive $k$th root of the displayed scale. Each monomial after scaling has integral $k$th power, hence is an algebraic integer. Their product is rational. Thus $N$ would divide the nonzero integer $Z$.

All conjugates of $\xi_i$ have absolute value at most $2^{r_+/k}$. Using the coefficient budgets, $h\le k$ and $9^4<2^{13}$,
$$
0<|Z|\le 2^{Ck+4DS}9^{4D h}\le2^{(C+13D)k+4DS}<2^n<N ,
$$
a contradiction.

### Numerical implications

At the first record-sized exponent, the [integer calculator](tail_projection.py) gives the following sufficient exclusions. The count $t$ covers the union of shifts in numerator and denominator. Constants are included in the coefficient budgets.

| Degree $D$ | Excluded through $t$ with $U=V=t$ | Excluded through $t$ with $U=V=2^{64}t$ |
|---:|---:|---:|
| 1 | 7 | 6 |
| 2 | 5 | 4 |
| 3 | 4 | 4 |
| 4 | 4 | 3 |
| 5 | 3 | 3 |

For example, even a ratio using up to seven shared shift positions and at most seven signed terms on each side cannot take the second backwards step. The formula for the first backwards step in §1 is unaffected. The tests compute exact rational multiplication determinants for small lifts, including degree seven at $n=133$, where an inverse of seven modulo the exponent does not exist.

## 4. Compressing the search over exponents

This experiment uses the constant seed to select a family. Actual factor detection uses only modular arithmetic. The organizing idea is the same as taking a local reduction of the whole [diagonal candidate tensor](PROTH.md#iterating-through-a-million-candidates) at once. The resulting algorithm is an instance of baby-step giant-step sieving, a [known technique in exponential sequences](https://cs.uwaterloo.ca/~cbright/reports/Bright_Curtis.pdf#page=94) also used by [srsieve](https://github.com/curtisbright/mepn-data/blob/master/srsieve/README).

I tested both signs of $9\cdot2^{n_0+30i}\pm1$ with $n_0=136279843$ and $0\le i<65536$. The final exponent is 138,245,893. All 131,072 numbers exceed the [GIMPS benchmark](https://www.mersenne.org/primes/). No full primality test was run at these sizes.

For an odd prime $q>3$, put $z=9\cdot2^{n_0}$ and $g=2^{30}$ in $\mathbb F_q$. With $i=u+256v$ the grid of central values is the rank-one matrix
$$
M_{uv}=(zg^u)(g^{256})^v .
$$
The two candidate matrices are $M\pm\mathbf 1\mathbf 1^\top$. A zero entry is exactly a match $zg^u=\pm(g^{-256})^v$. A hash table of 256 baby steps and 256 giant-step queries replaces the 65,536 individual comparisons. For each $q$ the implementation retains every repeated index, including when the step has small order. It can look up a residue and its negative with one key $\min(x,q-x)$, then check the original signs exactly.

Two filters remove impossible moduli before building that table.

1. All exponents are odd, so the central value is twice a square. A factor of the minus candidate requires $q\equiv1,7\bmod8$. For the plus candidate the possibilities are $1,3\bmod8$. This rule is in every timed method.
2. Take $d=\gcd(15,q-1)$. The even exponent $e=(q-1)/d$ removes the sign and kills $g$. A match therefore requires $(9\cdot2^{13\bmod d})^e=1\bmod q$, since $n_0\equiv13\bmod30$. In the larger run this reduced the primes requiring a table from 808,341 to 431,282.

### Measured results

Median elapsed time per full pass on the local Apple M4, excluding the common prime list and final CSV output. All paths use the same fixed-multiplier modular reduction in their walks. The [smaller run](results/orbit_small_times.csv) rotated five orders. The [larger run](results/orbit_full_times.csv) rotated four orders and omitted the linear walk.

| Method | Through $2^{18}$ | Through $2^{24}$ |
|---|---:|---:|
| Linear walk with the mod-8 filter | 2,858.37 ms | Unmeasured |
| Baby-step giant-step, separate signs | 34.78 ms | 1,627.26 ms |
| Shared sign key | 32.32 ms | 1,515.94 ms |
| Extra power filter, separate signs | 19.74 ms | 911.35 ms |
| Extra power filter and shared key | 18.52 ms | 851.40 ms |

At the larger bound the gain was **1.91×** over the separate-sign baby-step giant-step control and **1.07×** over the same filtered control. The 154× smaller-run comparison with the linear walk includes the established algorithmic change. These are comparisons within [one implementation](orbit_sieve.cpp), not a benchmark against production search software.

[Large run results](results/orbit_full.csv) use zero to indicate no factor through the bound. I found 54,556 minus and 54,920 plus composites, or **109,476 distinct rejections**. Of 21,596 unclassified numbers, 1,280 pairs had neither member rejected. The [independent replay](orbit_audit.py) used inverse baby powers, a Python dictionary and no character filters. It matched every least factor, the total 225,249 hits and the weighted hit sum. It separately verified primality and divisibility for every reported least factor. The [small run](results/orbit_small.csv) matched too.

### Deeper check on the first minus candidate

The [dedicated sieve](tail_sieve.cpp) covered primes from 5 through $2^{35}=34,359,738,368$ for $9\cdot2^{136279843}-1$. Of 1,480,206,277 primes in that interval, 740,101,847 passed the mod-8 restriction. No divisor was found. The [per-interval log](results/tail_sieve.csv) records 52,303 direct modular checks of the faster powering method, including all eligible small primes below $2^{20}$. The much smaller [previous check through $2^{30}$](results/twin_deep.csv) used separate code and no character filter. The plus neighbor has the known factor 266,198,243, outside the batch cutoff. Neither a zero in the batch file nor a deeper sieve certifies primality.

For the dedicated check, represent $2^{-a}$ as $2^{64-a}\bmod q$. A Montgomery square doubles $a$ and modular halving appends a one bit. Initializing from the leading bits of $n_0+64$ and processing the remaining 22 yields $2^{-n_0}$ directly. Equality to 9 detects exactly a minus factor.

## 5. Remaining target and reproduction

The most valuable open target is a compact representation that can propagate a dense projected trace without evaluating every earlier trace. The quartic result rules out a restricted way of exposing one coefficient. It leaves open algorithms that use implicit operators, larger coefficient sets or different number families. The factor sieve does not reduce the cost per full primality test.

From the repository root, these commands regenerate results locally. The searches replace the corresponding data and timing files. The full independent Python replay takes longer than the batched native run.

~~~sh
sh tools/build_cpu.sh
python3 tail_projection.py
build/tail_sieve 2 35 > results/tail_sieve.csv
build/orbit_sieve 18 5 > results/orbit_small.csv 2> results/orbit_small_times.csv
build/orbit_sieve 24 0 > results/orbit_full.csv 2> results/orbit_full_times.csv
python3 orbit_audit.py --full
python3 -m unittest -q
~~~

No assignments, public submissions or paid resources were used. The mathematical arguments are research notes without independent peer review, formal verification or a claim of priority.
