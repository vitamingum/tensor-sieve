# A faster search for Mersenne primes

Local results through 16 December 2026 · Apple M4

**Thirty-first round.** [Removing columns before the collision product](AXIS_STRIDE.md) forces a multiple of 12 in the exponent, then shifts rows so they share missing columns. At exponent 107 the median fell from 3.49 s to 1.45 s. The 127-bit proof took 40.45 s in a single run. The method remains exponential. Two bounds explain why simply adding local congruences cannot deliver the desired change in scaling.

**Thirtieth round.** [A single Mersenne coordinate from a grid of collisions](AXIS_COLLISION.md) replaces the full factor sweep with two lists and a polynomial contraction. The primality decision takes about $N^{1/5}$ work up to logarithmic factors. At exponent 107 it took 3.51 s, about 11× faster than our earlier tensor product and over a million times slower than folded Lucas–Lehmer. The largest test, the known prime $2^{127}-1$, took 111 s. The note proves a limit on further compression by this particular interval method.

**Twenty-ninth round.** [A reverse tensor sieve](REVERSE_TENSOR.md) cancels every mixed composite by parity and removes perfect powers in a final pass. A separate grouping of product pairs covered 100,000 integers through $2^{61}-1$ in 207 ms, with independent proofs for all 2,443 primes and 97,557 composites. At exponent 73, the Mersenne version found all factor pairs 46× faster than checking each admissible factor directly. Lucas–Lehmer remains much faster for single-number primality. No new record is claimed.

**Twenty-eighth round.** [A square tensor with a large rank gap](PARITY_TENSOR.md) would have full rank on a prime and less than one billionth of that rank on a composite for the four screened record-sized candidates. Their ranks remain unknown. Parity counts recovered verified divisors for three small Mersenne composites. An exact block method reduced the exponent of the work for a fixed projection from 1 to 2/3 in the value of the candidate. This is still exponential in its length.

**Twenty-seventh round.** [Binary search and full-width projections](PRIME_INTERVAL.md) give an exact prefix query for the paired family. A window of 64 record-sized numbers needs 137,000,186 setup squares before its first query. The multicore transform took 62.9 ms per round on two 41,241,319-digit candidates together, 10.87× faster than our single-threaded GMP pair implementation. This projects to about 100 days at constant throughput. All four large candidates timed in this round remain unclassified.

**Paired speed comparison.** [Nine ways to test the same pairs](PAIRED_SPEED.md) put separate optimized LLR and Proth tests first on the 8,680-pair scan. At 41,241,319 digits the shared tensor step took 0.688 s versus 0.690 s when the conventional tests also shared one square. These are partial timings. Both record-scale candidates remain unclassified.

**Twenty-sixth round.** [Two candidates, one fixed trace](PAIRED_GENERATOR.md) generates both neighbors $9\cdot2^{6k+3}\pm1$ and a common starting trace. In a wider scan, 2,401 primes including 214 twin pairs passed a second check. Both 41,241,319-digit examples survived trial factors through one billion. Four trace steps were completed. Neither is proved prime. Joint verification was slower at the larger tested sizes.

**Twenty-fifth round.** [A shorter trace check](SHORT_TRACE.md) uses the Mersenne form to make the tensor endpoint decisive. At exponent 107 it takes 28 squarings to verify a supplied trace, and 77 to generate it with the current generator. The full 105-step cost remains unchanged.

**Speed comparison.** [Head-to-head CPU benchmarks](PRIMALITY_SPEED.md) on 21 Mersenne inputs put both Lucas–Lehmer implementations ahead of the reduced tensor test on every input. At exponent 107, folded Lucas–Lehmer took 3.02 µs and the tensor test took 38.68 s. The 234× improvement reported below uses the earlier direct product as its baseline.

**Twenty-fourth round.** [A tensor certificate for primality](FOLDED_PRODUCT.md) makes the collective check work. Two different partitions of the full test for the known prime $2^{107}-1$ gave the same normalized product. At exponent 61 the packed calculation took 3.81 ms versus 891 ms for a direct evaluation of the same formula. This is an internal speedup. The work still grows exponentially with the exponent and a rank bound explains a limit on simple recursion.

**Twenty-third round.** [A multiplication table with local carries](CARRY_TABLE.md) characterizes compositeness for even-base powers plus one. A version for Mersenne numbers proved the small prime cases through exponent 19 and found composite witnesses at 11, 23, 29 and 37 without supplied divisors. Checking the 41,149,829-digit demonstration used a table built with its known divisor. A rank bound rules out compressing all inverse witnesses into a small sum of separated terms. The exhaustive search remains exponential.

**Twenty-second round.** [A rank-one batch sieve](TENSOR_JOIN.md) proves the 41,149,829-digit candidate composite. Its base 6,469,693,230 raised to 4,194,304 is −1 modulo 247,274,277,961,729. The screen rejected 433,049 of 1,048,576 candidates through $2^{48}$. At $2^{44}$ it ran 26.9× as fast as a dense scan and 3.59× as fast as a sorted lookup on the same grid. Accelerating the primality proof remains open.

**Twenty-first round.** [Tensor factorization in the elliptic ladder](ELLIPTIC_TENSOR.md) cuts a small-seed step from eleven large products to eight. A full-width step took 18.20 s with direct serial formulas, 15.51 s with factored serial formulas and 4.56 s with the factored parallel implementation. The largest complete small elliptic check improved from 32.06 to 20.04 ms. Conventional Lucas still won at 5.26 ms. The [later batch screen](TENSOR_JOIN.md) proves this example composite.

**Twentieth round.** [One pairing generates the split witnesses](PAIRING.md) for 46 small primes, including six with ten workers. We checked all 159 outputs and independently verified a single-coordinate alternative. The conventional common-base test was faster. The large example [now has a known factor](TENSOR_JOIN.md). Run `python3 pairing_demo.py` for a small complete certificate or `python3 pairing_demo.py --record-seed` to see the public seed.

**Nineteenth round.** [Ten independent parts of a primality certificate](SPLIT_ORDERS.md) replace intermediate checkpoints with separate order checks. A divisor argument for smooth fourth powers cuts the required orders. For the 41,149,829-digit example the longest check takes at most 5,604,409 modular products with a supplied witness. The usual generator still requires an exponent of at least 131,602,805 bits. The example was [subsequently factored](TENSOR_JOIN.md).

**Eighteenth round.** [Power reciprocity and the multiplication tensor](RECIPROCITY.md) predict a primality target 23 squarings early for a 41,179,702-digit number. The prediction passed the tail check. Evaluating the actual power of 3 is still open. [The coefficient bound](LIFT_BOUND.md) is attained at the first square root and strict at the second. On [the original Lucas ladder](OCTIC.md) a prescribed collision moves the skipped work into the starting pair. None of the large survivors has been proved prime.

**Seventeenth round.** [Binary search and five trace collisions](COLLISIONS.md) give a necessary pair collision by rung 136,279,839 for a prime. Two full-width calculations found no collision in 15 comparisons through rung 128. The 28-query bisection count assumes access to arbitrary rungs. The large candidate remains unclassified.

**Sixteenth round.** [Random access and a symmetric tensor](RANDOM_ACCESS.md) give exact jumps on two selected small composites, verified through 136,279,841 sequential steps. For the original record-sized candidate the new eight-dimensional matrix must be zero for a prime and invertible for a composite. The sign conditions were verified. Evaluating that matrix cheaply remains open. Two full-width screens excluded early hits through rung 128. A fresh 512-number experiment found no overall screening speedup. The large candidate remains unclassified.

**Fifteenth round.** [Binary search and recursive carry checks](RECURSION.md) locate early factors in 320 of 744 small composites. Trial division through 10,000 caught all 320 and 281 more. The factor check is constant across 102,205,753 transitions of the original ladder. Recovering 64 bits of a full-width next state took 3.734 ms on dense samples. Two inputs agree on those bits and both check words, then diverge. The record-sized candidate remains unclassified.

**Fourteenth round.** [A one-carry zero test](ENDPOINT.md) can reject a nonzero terminal value without computing the last intermediate residue. On 18 full-width test inputs the native check took 0.591 ms versus 30.022 ms for one ordinary transform square. The saving applies only at the end. All 744 composites in the smaller prime-length cohort were rejected, with all 24 primes sent to confirmation. The actual record-sized candidate remains unclassified. A separate size bound explains why this projection fails directly from the public seed.

**Thirteenth round.** [Prime-length cyclic tensors](RUNGS.md) use the actual prime step count of 136,279,841. A second family makes every frequency available individually for prime outputs. All 24 small prime examples used every frequency. The large sieve rejected 55,327 of 65,536 numbers by explicit factors. [Delayed carry experiments](FUSION.md) combined ten full-width steps into one reconstruction and matched the saved GMP output. The block cost 54.96 seconds versus 0.323 seconds normally. No record-sized prime has been proved.

**Twelfth round.** [An exact weighted transform and a sharp coefficient bound](WEIGHTED.md) accelerates the first 128 steps on $9\cdot 2^{136279843}-1$. Median time including the auxiliary prime search and proof was 4.00 s versus 43.58 s for single-threaded GMP. The largest complete smaller test gained 1.89×. The record-sized candidate remains unclassified. A 58-bit field suffices and is minimal for the stated signed recovery model. [Three cold comparisons](results/weight_cold.csv) matched byte for byte.

**Eleventh round.** [Checking projected order witnesses](LINKS.md) gives deterministic parallel verification and a lower bound in a restricted group model. On the known prime $7\cdot2^{88066}+1$ verification took 0.293 seconds with eight workers, versus 6.235 seconds for a fresh one-worker test. Producing the evidence still took 6.222 seconds. A separate randomized checker has a sharp error bound. Run `build/replay_links < results/links_proof.csv` after building to check all five exact certificates.

**Tenth round.** [The fixed-seed projection and batch screen](PROJECTION_LIMIT.md) saves one final square and identifies a quartic constraint on a trace coefficient of every rank-one witness. A batched sieve rejected 109,476 of 131,072 record-sized candidates and ran 1.91× as fast as the separate-sign baby-step giant-step control. No factor of the first minus candidate was found through $2^{35}$. Its primality is unresolved. No large first-test speedup was demonstrated.

**Ninth round.** [One tensor identity for the number and its witness](GENERATOR.md) selects the prime members of a signed pair and constructs a rank-one projector. The same seed 345946302 works for every prime output of the family $9\cdot2^{30t+13}\pm1$. The more general search produced [five pairs and their ten short witnesses](results/twin_witness.csv) through 470 digits per prime. The packed calculation was slower than separate tests. A conventional [record-size screen](results/twin_record.csv) certified 111 composites and left 17 unclassified. No record-size primality result.

**Eighth round.** [A primality witness from opposite roots](NORMS.md) extends the near-quarter argument to both signs and gives a deterministic polynomial certificate. Pairing trace norms produced 83 distinct small primes. None of 61,440 unseeded polynomial tests succeeded on the larger Proth fixtures. A separate generalized Fermat sieve found factors for 55 of 171 record-sized integers, with 116 unclassified. The witness producer remains the main obstacle. Run `python3 study_norm.py` and `python3 gfn_audit.py --full` for the experiments.

**Seventh round.** [Checking a prime claim with folded checkpoints](ORDER.md) applies Pietrzak's proof of exponentiation and checks the last steps exactly. Compact checking was 14.37× faster than a full retest on one known Proth prime, using a hash-based probabilistic argument. The initial search still costs the full test plus proof overhead. This is experimental. See the note for the separate random-check guarantee, known prior work and timing limits.

**Sixth round.** [The near-quarter Proth verifier](QUARTER.md) reduces verification to 34,079,862 squares for the record batch and excludes a cube exception. Five more composite certificates leave 127,195 unclassified. [One witness for multiple primes](SHARED.md) gives a tensor count and measured costs of three batching methods. The full witness construction still needs the usual total squarings. Run `python3 study_quarter.py check` for an independent replay.

**Beyond Mersenne.** [Proth candidates and a short witness](PROTH.md) covers 1,048,576 numbers larger than the current record. I verified proper divisors for 921,376. The other 127,200 remain unclassified. A supplied witness takes roughly one third of the usual squarings to check. The known construction uses the other two thirds. Run `python3 proth_batch.py build/proth` to reproduce the sieve and small tests.

**Fifth round.** [What the local tensor loss measures](TENSOR_LOSS.md) derives the original score inside the trace tensor, then detects a signed branch by comparing two twists. [Exponent-specific seeds](EXPONENT.md) save two guaranteed steps on the double family for prime exponents at least 31 and eleven in the particular case 127. The 567-case benchmark found no elapsed-time gain. The same note gives a bound on direct formulas using sparse bit shifts. Run `python3 -m unittest -q` to check all experiments.

**Fourth round.** [Rank-two construction, degree bound and record-scale timing](RANK_TWO.md) gives a linear-time recurrence in the number of squarings, matching the standard Lucas–Lehmer count. I verified 28 saved witnesses up to 86,243 bits. The fresh 150-million-bit GPU timing projects to 11.34 days per full LL test on this Mac. No new record prime was found. Try `python3 rank_two.py 127`. After `sh tools/build_cpu.sh`, use `python3 tools/verify_projection.py` to check all saved fourth-round certificates.

**Third round.** [Constructing a witness from a multiplication tensor](WITNESS.md) gives an explicit determinant construction and a two-coordinate alternative. Both generate witnesses without an LL prefix. They cost more than the ordinary prefix. The note includes a local tensor loss bound, exact order tests and a matched screening comparison. Try `python3 tensor_witness.py 31 --method explicit` or `python3 tensor_witness.py 127 --method pair`. Run `python3 -m unittest -v` to check the saved witnesses and the other experiments.

**Second round.** [Double Mersenne proof and witness tests](DOUBLE.md) derive a way to verify a proposed witness in about one quarter of a Lucas–Lehmer run using a recent divisor theorem. A cheap way to generate that witness remains open. [Screening, transform timings and tensor derivations](ROUND2.md) report the known-factor replay, two further cohorts, and a 2.07× improvement within an experimental CPU transform at 150 million bits. No 10× end-to-end gain or new record prime was found.

Run `python3 audit_round2.py` for the new data checks and `python3 double.py --double` for the nested examples. [Full reproduction instructions](ROUND2.md#reproduction) include the intentionally failing numerical control.

## First round

**Use the tuned GPU test for throughput. Keep the tensor screens experimental.** The best validated setting reduced median time per probable-prime step by 12.1% on this Mac. None of the additional filters saved time in the first small comparison. No PrimeNet assignment was reserved, no result was submitted and no cloud resources were used.

## The benchmark is already composite

For the example in the supplied note, ordinary trial factoring found a divisor at the 63rd multiplier.

```python
p = 150_000_001
q = 2 * 63 * p + 1                         # 18,900,000,127
assert q.bit_length() < p and pow(2, p, q) == 1
```

This is a complete compositeness certificate. It avoids constructing the 45-million-digit candidate. The [verification script](verify.py) rediscovers the divisor from the exponent, verifies that both p and q are prime, and checks a Fourier coordinate. This is a useful benchmark, with no claim to a new factor discovery.

## What got faster

| Test | Reference | Selected | Comparison |
|---|---:|---:|---:|
| GPU base-3 PRP at p = 150,000,001 | 8.135 ms/step | 7.154 ms/step | 12.1% less time |
| Projected squaring time for that size | 14.12 days | 12.42 days | 1.70 days less |
| Full CPU Lucas–Lehmer at p = 19,937 | 0.6250 s | 0.1726 s | 3.62× as fast |
| Full CPU Lucas–Lehmer at p = 19,949 | 0.6264 s | 0.1729 s | 3.62× as fast |

**GPU.** Built [PRPLL at 1f58cbc](https://github.com/gwoltman/gpuowl/tree/1f58cbc624bc8659f01ee556398bf164f32a500d) with Metal. Ten configurations were sampled in a [pilot](results/pilot) and [follow-up](results/sweep). The two configurations below were then compared over four fresh pairs of 2,000 iterations each. Each pair started at 3, and order reversed on alternate pairs. All four favored the selected layout.

| PRPLL transform | Pair 1 | Pair 2 | Pair 3 | Pair 4 |
|---|---:|---:|---:|---:|
| Default `4:1K:6:256:101` | 7,766.4 | 7,629.7 | 8,503.1 | 9,040.4 |
| Selected `4:512:6:512:101` | 6,898.8 | 6,873.0 | 7,447.2 | 7,409.7 |

Values are microseconds per iteration from [PRPLL's logs](results/validation). Both use the same 3M transform length and arithmetic type. Changing the layout changes how the GPU handles the data. The median ratio excludes the selection and checkpoint runs. Some CPU work overlapped the later trials and timings varied. The first two pairs alone give about 10.6% lower median time. This is a local tuning result against automatic settings and is sensitive to hardware and exponent range.

Only 2,000 of 150,000,001 sequential squarings were timed per run. The projections multiply the reported step times by p. They exclude startup, final checks, proof generation, interruptions, and possible sustained thermal effects. A PRP pass requires independent Lucas–Lehmer confirmation. The benchmark disables proof output to keep disk use small. Leave proofs enabled for real first-time work.

All 19 samples reached PRPLL's checked stop with the same low 64 bits, `ab2b98556e771a7e`. The four pilot runs and a separate [repeat of the selected configuration](results/checkpoint) also had identical SHA-256 hashes of the saved Gerbicz product payload. Its residue modulo the divisor above was 2,741,048,785, independently predicted by `pow(3, 1 + 2**1000, q)` from the two block starts. The [harness](tools/metal_bench.py) checks both on each new run. The saved product is distinct from the final PRP residue.

**CPU.** [Two GMP kernels](ll.cpp) implement the full deterministic recurrence. General division is compared with splitting the square at bit p and adding the halves, since 2^p is 1 modulo the candidate. One correction handles subtraction of 2 and normalization. Each of four alternating pairs matched over the full final residue, zero for 19,937 and nonzero for 19,949. [Raw timings](results/ll.csv) cover all p−2 steps. This established optimization is already familiar in Mersenne arithmetic. The ratio against ordinary GMP division cannot be applied to optimized PRPLL.

## What the tensor experiments showed

The [research note](RESEARCH.md) derives an exact three-index formula for the change in local tensor loss under cyclic convolution, identifies a whole-ring rank obstruction, and extends the copied-index bound to arbitrary nonsingular integer maps on every leg. The arguments use [the arithmetic tensor geometry manuscript](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/README.md) and [the ERH functional rules](https://4unitmaths.com/erh-openai.pdf#page=28). The [abc manuscript](https://github.com/openai/math/blob/main/preprints/The-abc-conjecture-December-11-2026/README.md) bounds sizes in terms of radicals. In the triple 1 + N = 2^p the radical is 2N for every squarefree N, including composites. The [authors describe these manuscripts as research material](https://github.com/openai/math). We have not audited their full proofs.

* **Two exact scores.** Both agree with Lucas–Lehmer for all 30 odd prime exponents through 127, with 11 primes and 19 composites. The inputs in [data](data) were factored with GNU factor. Recursive Lucas certificates for factors above the trial-division cutoff are included. [The audit](score.py) verifies them before comparing rational scores. Knowing the factors makes this a validation exercise.
* **One quadratic output map.** The determinant of S²−S−I for a cyclic shift S gives a Lucas number up to sign. A GCD found [335 proper factors](results/lucas_hits.csv) across 9,591 odd prime exponents up to 100,000. All were at most 33 bits. The largest was 5,054,299,039. On the benchmark exponent the [single probe](results/record_probe.csv) took 0.43 s to construct the inputs and 25.84 s for the GCD. It returned 1, missing the known factor. A miss is inconclusive.
* **Incremental yield.** The [small comparison](results/screen.csv) starts with all 534 primes from 127 through 4,096. Trial factoring through 65,536 eliminated 142. Base-3 P−1 with B1 = 31 eliminated another 92. A quadratic grid covering stage-2 primes through 495 eliminated 53. The remaining 247 included seven PRP passes, independently confirmed by Lucas–Lehmer. Every rejection has a proper divisor. The quadratic Lucas-number probe found 32 factors in the original 534 and **zero** on those 247 survivors.

| Additional work on all 247 survivors | Factors | Cost | PRP time avoided | Net time saved |
|---|---:|---:|---:|---:|
| Continue the quadratic P−1 grid by 32 rows | 12 | 0.624 s | 0.067 s | −25.1% |
| Fourth powers, 16 rows | 1 | 0.704 s | 0.002 s | −31.7% |
| Sixth powers, 16 rows | 6 | 1.067 s | 0.053 s | −45.8% |

These are alternative paths on the same inputs. Do not add the counts. The Python comparison charges setup and GCD for each new filter, reuses existing stage-1 work and measures a full PRP on every survivor. Net savings equal the sum of the PRP costs of eliminated candidates minus the total filter cost, divided by the 2.215 s baseline. The bounds and sizes deliberately keep this experiment small. They do not model the distribution or throughput of live GIMPS work.

## Route to a record attempt

[GIMPS lists M136279841](https://www.mersenne.org/primes/) as the largest known prime with 41,024,320 digits. Its [15 December milestone report](https://www.mersenne.org/report_milestones/) showed every exponent below 143,161,703 already tested at least once. The frontier moves. Use first-time work assigned by PrimeNet after the standard filters. A manually selected large prime exponent can duplicate finished or assigned work.

1. For a new discovery use [the GIMPS workflow](https://www.mersenne.org/various/math.php) with trial factoring, P−1, then a base-3 PRP with proof. Verify a positive independently with Lucas–Lehmer on different software and hardware. The proof certifies the computation. It does not turn a PRP into a primality theorem.
2. To target under one day around p = 150 million, aim below **576 microseconds per iteration** before overhead. For six hours aim below **144 microseconds**. [SaladCloud measured](https://blog.salad.com/saladcloud-benchmarks-bitcoin-puzzle-prime-tests-rsa-260-sieving) 131.2 microseconds on an RTX 5090 at the smaller record exponent and projected 5.0 hours. No full test was run there. Use the local harness on the actual GPU and tune for its assignment range before extrapolating. Parallel devices can test independent exponents.
3. The [second round](ROUND2.md) tests whether changing the matrix reaches large factors outside the orders covered by P−1. A factor-selected data set cannot estimate the population hit rate. For deployment, measure the incremental rejection rate on held-out survivors and require positive time savings including all costs. Avoid rejecting or ranking candidates from an unvalidated heuristic.

## Reproduce

Run from the repository root. To try the [reverse tensor sieve](REVERSE_TENSOR.md) and verify the saved results, use Python 3.10+ with its standard library.

```sh
python3 reverse_tensor.py 49
python3 audit_reverse.py
```

The full test suite calls native executables and shared libraries. Build them before running the tests. The full CPU build uses a C++17 compiler, GMP with C++ bindings, and the macOS Accelerate framework.

```sh
sh tools/build_cpu.sh
python3 -m unittest -v
python3 verify.py
python3 screen.py --summary < results/screen.csv

mkdir -p build
python3 score.py > build/scores.csv
python3 screen.py > build/screen.csv
python3 screen.py --summary < build/screen.csv
build/ll
build/lucas_screen 179
build/lucas_screen --scan > build/lucas_hits.csv
build/lucas_screen 150000001
```

For a bounded local benchmark on Apple Silicon, use the following. The build uses the pinned upstream source under `build/gpuowl`, downloaded only if missing. Each trial creates an empty scratch directory and ignores any work queue. Choose a new output directory for another run. The expected stop message in the logs is `Exception "stop requested"` after the checked iteration.

```sh
sh tools/build_metal.sh
python3 tools/metal_bench.py --output build/compare --repeat 4 default hybrid101
```

For a Linux host with a CUDA toolkit in the default location and a C++20 compiler, the equivalent bounded comparison uses the upstream CUDA build. Only Metal was exercised here. The selected layout applies to the fixed benchmark. Do not force it on unrelated sizes or devices. The harness requests no assignments, accepts no credentials and never uploads results.

```sh
git clone https://github.com/gwoltman/gpuowl.git build/gpuowl-cuda
git -C build/gpuowl-cuda checkout --detach 1f58cbc624bc8659f01ee556398bf164f32a500d
make -C build/gpuowl-cuda -j4 CUDA=1
python3 tools/metal_bench.py --binary build/gpuowl-cuda/build-cuda/prpll \
  --output build/cuda-compare --repeat 4 default integer hybrid101
```
