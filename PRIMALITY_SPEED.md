# How fast is the tensor test?

15 December 2026 · Apple M4 · single CPU thread · GMP 6.3.0 · Clang C++17 with optimization level 3

## What the clock includes

The [benchmark](primality_speed.cpp) compares five implementations on the same 21 numbers $M_p=2^p-1$. Seven are prime and fourteen are composite. The inputs are all prime exponents from 11 through 89, plus 107. The largest matches the [previous tensor demonstration](FOLDED_PRODUCT.md). Every timed call checks the exponent and builds the number. The interval includes computing the verdict and cleaning up local working storage. It excludes program startup, console output and result validation by the study driver.

* **Tensor** runs the existing reduced product with seed 3 and full coverage. The benchmark calls the same C++ kernel used for the previous demonstration, including preparation, packed multiplication, extraction, factor checks and the final greatest common divisor. A successful full check is a proof. A proper divisor proves compositeness. An unresolved run would fail validation.
* **Lucas–Lehmer** starts at 4 and repeats $s\gets s^2-2\pmod{M_p}$ exactly $p-2$ times. Zero proves primality for these prime exponents. We time two versions, one with ordinary GMP division and one that folds high bits back into the low $p$ bits using $2^p\equiv1$. The main comparison uses the folding version at every size.
* **Miller–Rabin** takes one strong probable-prime test with base 3. Here $M_p-1$ is twice an odd integer, so the test checks whether $3^{(M_p-1)/2}$ is $1$ or $-1$ modulo $M_p$. Failure proves compositeness. A pass alone does not prove primality.
* **GMP** calls `mpz_probab_prime_p(N,25)`. The argument 25 is a library parameter. We made no assumption about the number of individual rounds. The output files preserve the distinction between composite, probable prime and prime.

The program rotates the order of the methods between rounds. Short tests run in batches calibrated to roughly 4 ms or longer. Tensor runs from exponent 79 onward are individually timed. Each result below is the median of seven per-call timings, except at exponent 107, where it is the median of three. These are repeated measurements on a shared laptop, with no adjustment for background load. Repeated identical inputs favor warm caches. A composite verdict from Lucas–Lehmer or Miller–Rabin does not supply the factor that the tensor method returns. The comparison measures time to a verdict. Factor extraction is an extra output of the tensor method.

## Timings

**Lucas–Lehmer was faster on all 21 inputs.** At $2^{107}-1$, the median was 3.02 µs for Lucas–Lehmer with folding and 38.68 s for the tensor test. The three tensor runs ranged from 38.49 to 38.80 seconds. The earlier 234× gain measured two ways to compute the same product at exponent 61. Here the reduced tensor method still took 1,902 times as long as Lucas–Lehmer with folding on that input.

| Exponent | Result | Tensor | LL division | LL folding | MR base 3 | GMP (25) | Tensor time / LL folding time |
|---:|---|---:|---:|---:|---:|---:|---:|
| 11 | composite | 1.241 µs | 0.227 µs | 0.250 µs | 0.163 µs | 0.042 µs | 4.96× |
| 13 | prime | 1.430 µs | 0.253 µs | 0.295 µs | 0.173 µs | 0.055 µs | 4.84× |
| 17 | prime | 2.772 µs | 0.319 µs | 0.355 µs | 0.190 µs | 0.136 µs | 7.82× |
| 19 | prime | 3.337 µs | 0.352 µs | 0.391 µs | 0.198 µs | 0.215 µs | 8.53× |
| 23 | composite | 4.745 µs | 0.416 µs | 0.465 µs | 0.217 µs | 0.040 µs | 10.20× |
| 29 | composite | 10.109 µs | 0.537 µs | 0.599 µs | 0.237 µs | 0.886 µs | 16.87× |
| 31 | prime | 13.399 µs | 0.569 µs | 0.658 µs | 0.241 µs | 0.482 µs | 20.38× |
| 37 | composite | 32.733 µs | 0.772 µs | 0.774 µs | 0.271 µs | 1.249 µs | 42.30× |
| 41 | composite | 63.072 µs | 0.852 µs | 0.832 µs | 0.289 µs | 1.389 µs | 75.79× |
| 43 | composite | 88.706 µs | 0.893 µs | 0.919 µs | 0.291 µs | 0.618 µs | 96.54× |
| 47 | composite | 173.676 µs | 0.965 µs | 1.021 µs | 0.309 µs | 0.675 µs | 170× |
| 53 | composite | 498.318 µs | 1.090 µs | 1.091 µs | 0.329 µs | 1.803 µs | 457× |
| 59 | composite | 1.711 ms | 1.213 µs | 1.276 µs | 0.358 µs | 0.835 µs | 1,340× |
| 61 | prime | 2.445 ms | 1.246 µs | 1.285 µs | 0.356 µs | 2.430 µs | 1,902× |
| 67 | composite | 8.957 ms | 2.636 µs | 1.922 µs | 1.370 µs | 2.617 µs | 4,661× |
| 71 | composite | 16.514 ms | 2.847 µs | 2.035 µs | 1.484 µs | 2.781 µs | 8,113× |
| 73 | composite | 25.896 ms | 2.946 µs | 2.143 µs | 1.525 µs | 5.127 µs | 12,086× |
| 79 | composite | 79.046 ms | 3.207 µs | 2.340 µs | 1.585 µs | 3.129 µs | 33,778× |
| 83 | composite | 163.306 ms | 3.379 µs | 2.318 µs | 1.628 µs | 3.265 µs | 70,456× |
| 89 | prime | 563.647 ms | 3.634 µs | 2.695 µs | 1.733 µs | 7.425 µs | 209,110× |
| 107 | prime | 38.68 s | 4.366 µs | 3.021 µs | 2.062 µs | 6.340 µs | 12,805,896× |

The full tensor test also lost on each composite. At exponent 83, for example, it took 163 ms and returned the divisor 167. The single Miller–Rabin round took 1.63 µs to reject that number without identifying a divisor. The comparison does not test a separate tensor sieve or a deliberately truncated tensor search.

For a record search, keep Lucas–Lehmer as the proof baseline. It takes $p-2$ modular squarings. The [tensor formula](FOLDED_PRODUCT.md) has a factor-index range of roughly $2^{p/2}/(2p)$. Even an ideal square packing has a side length near $2^{p/4}/\sqrt{2p}$. This explains why the gap grows so quickly. It does not give a wall-clock forecast at record size.

## Reproduce the measurements

From the project root, run

```sh
python3 primality_speed.py --run
python3 -m unittest -q test_primality_speed
```

The first command rebuilds the executable, runs the benchmarks and writes [summary medians and ratios](results/primality_speed.csv). It takes a little over two minutes on the test machine. Running `python3 primality_speed.py` alone validates and summarizes the saved [11–89 rounds](results/primality_speed_small.csv) and [107 rounds](results/primality_speed_large.csv) without timing them again. [The study driver](primality_speed.py) checks verdicts, batch arithmetic, rotation order and repeat counts.
