# Two layers of products for elliptic witnesses

[Python formulas](elliptic_tensor.py) · [Whole checks](elliptic_study.py) · [GMP kernel](elliptic_layers.cpp) · [Independent tests](test_elliptic_tensor.py) · [Previous construction](PAIRING.md)

**Yes, tensor factorization helps an elliptic step.** At the full 136,696,773-bit width the same step went from 18.20 s with direct formulas to 15.51 s after factoring the products on one thread, then to 4.56 s with four parallel products per layer. That is one observation of one step. A [later experiment](TENSOR_JOIN.md) proved this candidate composite. In the largest complete smaller example the conventional common-base Lucas check was still 3.81 times as fast as the revised elliptic check.

The split formulas are a specialization of [Montgomery differential addition and doubling](https://www.hyperelliptic.org/EFD/g1p/auto-montgom-xz.html) with zero middle coefficient. The [small-difference operation count](https://eecm.cr.yp.to/eecm-20111008.pdf#page=12) is known. The tensor view explains why the sign of the curve matters for this implementation. There is no priority claim.

## 1. Which tensor changes the cost?

For the same candidates $N=x^{4h}+1$, let $m=x^{2h}$ and $i=m\bmod N$, so $i^2=-1$. Write the two curve models as
$$
 E_{s,d}:\quad y^2=X^3+s d^2 X,\quad s\in\{-1,+1\},\qquad
 d=a^3+s a,\quad S=(da,d^2).
$$
The normalized coordinate is $u=X/d$. Use $(X:Z)$ below for its projective representation, distinct from the affine curve abscissa above. If $u=i v$, then the old minus-model doubling and addition formulas in $u$ become the plus-model formulas in $v$. This can be verified directly, since $i^2=-1$. The new point with normalized coordinate $a$ in the plus model corresponds to normalized coordinate $ia$ in the old one. Using the same small integer in both models selects different points. The old input itself can also be kept using the rank-three version below.

Take adjacent ladder points $(X:Z),(U:V)$ with fixed difference $(a:b)$. The bilinear map in the addition formula is
$$
 (C,E)=(XU-s ZV,\ XV-ZU),\qquad
 \text{sum}=(b C^2:a E^2).
$$
For the old sign one can use $j=XU$, $k=ZV$ and $l=(X-Z)(U+V)$, giving $(j+k,l-j+k)$. These are three products instead of four. For doubling take $A=(X+Z)(X-Z), B=2XZ$. The sum and difference of $(A+B)^2,(A-B)^2$ give the doubled point up to a common factor of 2.

For the plus sign, split the bilinear map into two products. Write $L=X+Z,\ R=X-Z$. Here is the complete ladder step for the bit that doubles the first point. Swap inputs and outputs for the other bit.

| Parallel layer | Product 1 | Product 2 | Product 3 | Product 4 |
|---|---|---|---|---|
| 1 | $A=L^2$ | $B=R^2$ | $C=L(U-V)$ | $E=R(U+V)$ |
| 2 | $2AB$ | $(A+B)(A-B)$ | $b(C+E)^2$ | $a(C-E)^2$ |

The first pair is twice the direct doubling coordinates, and the last pair is four times the direct differential sum coordinates. Those scales are units for odd $N$. For the raw seed $b=1$ and $a$ is small. The count excludes additions, reductions and small constant multipliers. A full-width projective difference can add up to two large multiplications.

| Raw step | General products | Squares | Total |
|---|---:|---:|---:|
| Original direct formulas | 6 | 5 | 11 |
| Factored, original sign | 5 | 4 | 9 |
| Factored, plus sign | 4 | 4 | 8 |

**A restricted optimality claim.** For these four homogeneous quartic outputs on independent formal inputs with fixed nonzero $a,b$, eight products suffice and are necessary in the two-layer model of quadratic forms followed by quartics, with linear combinations free. In odd characteristic the layer-1 Jacobian determinant in coordinates $(L,R,U-V,U+V)$ is $4L^2R^2$. The layer-2 determinant is $32ab(A^2+B^2)(C^2-E^2)$. Both are nonzero polynomials, so the composite has generic rank four. Fewer than four first-layer values would force rank below four by the chain rule. Fewer than four quartic products would make the outputs linearly dependent. This bound does not apply to different projective scalings, points restricted to a special trajectory, a different certificate or a larger block of steps.

## 2. Generating the pairing input and checking orders

The ladder returns both $[k]S$ and $[k+1]S$. Let their normalized coordinates be $v,w$. Put $f(t)=t^3+s t$. The chord rule recovers the full first point with no square-root extraction,
$$
 X_k=d v,\qquad Y_k=\frac d2\big(f(v)+d-(v-a)^2(w+v+a)\big).
$$
Indeed the squared slope is $d(w+v+a)$ and $Y_S=d^2$. One inversion suffices to convert both projective coordinates to affine ones. The producer rejects a nonunit denominator. The resulting point goes to the [existing Weil pairing](pairing_witness.py) and the final scalar witnesses to the independent [split verifier](split_orders.py). For the new sign the curve coefficient is $+d^2$, with $J(X,Y)=(-X,iY)$ unchanged. For prime candidates $-1$ is a fourth power because $N\equiv1\bmod8$. The same point-count argument applies when $d$ is a quadratic residue.

For the [one-coordinate certificate](PAIRING.md), write $c=\operatorname{rad}(x)$ and $B=[m/c]S$. The ten checks need $U_p=[c/p]B$. Splitting the prime factors into two sets of products $l,r$ lets us recurse on $[r]B$ for the left set and $[l]B$ for the right. On the ten-prime example this replaces 289 binary transitions with 97, before counting initial doublings. We check $[c]B=O$ once via $U_2$, for which $X^2+s Z^2=0$ with both coordinates units. Consequently $[p]U_p=O$ holds for every worker. The same nonzero and independence tests still apply. Nonunit inputs to intermediate ladders are rejected. This product tree helps most on small controls. Its saving is constant when $h$ grows with the same base.

## 3. Measurements

All 512 [controls](results/elliptic_controls.csv) matched the earlier classifications. 38 of the 46 primes passed with the first filtered plus seed and all 46 passed within the 12-attempt limit. None of the 466 composites passed. All 159 original scalar outputs were recovered exactly by the minus version. The plus version generated another valid set, verified by the original scalar tests. The two models need not give the same scalar outputs.

**Complete smaller runs.** On the largest ten-prime control, $x=2\,232\,044\,164\,350$, $h=8$, the modulus is 1,313 bits. [Ten rotating trials](results/elliptic_times.csv) used preselected successful seeds, with searches and retries excluded. The first five rows test the raw seed for the full certificate. All rows are Python medians.

| Method | Milliseconds |
|---|---:|
| Original raw elliptic check | 32.058 |
| Change just the initial ladder, same seed | 31.116 |
| Change just the order-check tail, same initial ladder | 23.651 |
| Both changes, minus sign | 22.650 |
| Both changes, plus sign | 20.041 |
| Common-base Lucas check | 5.262 |
| Generate all scalar outputs, original pairing route | 54.992 |
| Generate them, revised minus route | 51.544 |
| Generate them, revised plus route | 50.289 |
| Generate them, conventional common base | 14.443 |

The order-check tail change includes the product tree, removing redundant tests and using factored formulas in the tree. Timing of scalar generation excludes validation. It improves by about 9% in speed for the plus route, well below the isolated ladder gains.

**Native prefix runs.** For $x=6\,469\,693\,230$ we took actual leading bits of $x^{2h-1}$, starting after 12 warm transitions. These are [six rotating GMP trials](results/elliptic_layers.csv) per method. The table reports milliseconds per bit. Both adjacent outputs were checked up to projective scale against direct formulas. The cross-model check also used the rotation by $i$.

| Modulus bits | Direct serial | Direct parallel | Rank-three serial | Split serial | Split parallel | Two serial squares |
|---:|---:|---:|---:|---:|---:|---:|
| 16,687 | 0.246 | 0.106 | 0.227 | 0.200 | 0.078 | 0.049 |
| 133,493 | 4.930 | 1.416 | 4.742 | 4.156 | 1.102 | 1.012 |
| 1,067,944 | 52.660 | 15.197 | 50.075 | 44.252 | 12.251 | 10.679 |

Methods 0 and 1 use direct minus formulas, 2 uses factored minus, 3 and 4 use split plus, and 5 times two squares as a workload comparison. The direct parallel method dispatches five tasks then four, and the split parallel method dispatches four then four. At the largest width above, the split method was 1.24 times as fast as the direct parallel method and 4.30 times as fast as direct serial. Two squares are a reference workload, not a complete Lucas implementation.

**Actual candidate.** For $h=2^{20}$, the [first filtered plus seed](results/elliptic_seeds.csv) is 67. We used 82, which also passed both symbol conditions and was the small integer used in the earlier study. The [record-width run](results/elliptic_record.csv) used the same plus point for all three methods. After the leading bit and 13 warm transitions, all four coordinates were at least 136,696,771 bits. Preparation of that common state took 42.45 seconds. On the next bit, direct plus serial (method 6) took 18.203 s, split plus serial 15.512 s and split plus parallel 4.555 s. Exact comparisons checked all four residues against the known factors 2 and 4 before writing their short checksums. This is one sample per method, with no direct parallel control at this width. No full test was attempted.

## 4. Why the shorter scalar still matters less than it appears

[Multiplication by $k$ on an elliptic curve has degree $k^2$](https://math.mit.edu/classes/18.783/2025/LectureSlides5.pdf#page=18). Its induced coordinate map also has degree $k^2$ since the coordinate projection has degree two on both sides. In a division-free circuit that produces polynomial numerator and denominator from a variable coordinate, with coefficients independent of that variable, multiplication depth $d$ permits degree at most $2^d$. This gives the lower bound $\lceil 2\log_2 k\rceil$ for a general symbolic coordinate map. It counts every multiplication of variable expressions, including products with the input itself.

Here $k=x^{2h-1}$ gives a lower bound of 136,696,707 layers. Ordinary powering to $(N-1)/c=x^{4h-1}$ uses 136,696,739 squarings in a binary method, plus multiplications. Neither number is a runtime bound for a fixed small input. The symbolic bound explains why halving the scalar bit length does not automatically halve the cost. A more promising shortcut would exploit a relation specific to the chosen seed or to a block of consecutive points.

## Replay

Use the existing macOS GMP and Accelerate build. The Python study rewrites its own CSV outputs. The record command performs large arithmetic and prints a CSV including a single timed step per method.

~~~
python3 elliptic_study.py
sh tools/weights_compile.sh elliptic_layers.cpp elliptic_layers
build/elliptic_layers quick
build/elliptic_layers
build/elliptic_layers record
python3 -m unittest -q test_elliptic_tensor
~~~

