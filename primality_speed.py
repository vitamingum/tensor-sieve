"""Validate the raw benchmark logs and summarize median per-call timings."""
from collections import defaultdict
from pathlib import Path
from statistics import median
import csv
import math
import subprocess
import sys

RESULTS = Path('results')
METHODS = ('tensor', 'll_mod', 'll_fold', 'mr3', 'gmp25')
PRIMES = {13, 17, 19, 31, 61, 89, 107}
SIZES = (11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
         67, 71, 73, 79, 83, 89, 107)


def summarize():
    by_key = defaultdict(list)
    versions = set()
    for part in ('small', 'large'):
        with (RESULTS / f'primality_speed_{part}.csv').open(newline='') as f:
            for r in csv.DictReader(f):
                p, method = int(r['p']), r['method']
                if p not in SIZES or method not in METHODS or (p == 107) != (part == 'large'):
                    raise ValueError('unexpected case')
                versions.add(r['gmp'])
                expected = {'prime'} if p in PRIMES else {'composite'}
                if p in PRIMES and method in ('mr3', 'gmp25'):
                    expected.add('probable')
                if r['verdict'] not in expected:
                    raise ValueError(f'verdict mismatch on {p} with {method}')
                timing = int(r['batch_ns']) / int(r['runs'])
                if timing <= 0 or not math.isclose(timing, float(r['ns_per_call']), rel_tol=1e-11):
                    raise ValueError('batch timing mismatch')
                expected_method = METHODS[(int(r['position']) + int(r['repeat']) - 2) % len(METHODS)]
                if method != expected_method:
                    raise ValueError('method order mismatch')
                by_key[p, method].append((int(r['repeat']), timing, r['verdict']))
    if len(versions) != 1:
        raise ValueError('expected a single GMP version')
    result = []
    for p in SIZES:
        repeats = 3 if p == 107 else 7
        entry = dict(p=p, truth='prime' if p in PRIMES else 'composite', repeats=repeats)
        for method in METHODS:
            trials = by_key[p, method]
            if sorted(t[0] for t in trials) != list(range(1, repeats+1)):
                raise ValueError(f'missing or duplicate trials for {p} with {method}')
            timings = [t[1] for t in trials]
            entry[method+'_us'] = median(timings)/1000
            if method == 'tensor':
                entry['tensor_min_us'] = min(timings)/1000
                entry['tensor_max_us'] = max(timings)/1000
            if method == 'gmp25':
                entry['gmp_verdict'] = trials[0][2]
        for method in METHODS[1:]:
            entry['tensor_over_'+method] = entry['tensor_us']/entry[method+'_us']
        result.append(entry)
    return result


def main():
    RESULTS.mkdir(exist_ok=True)
    if sys.argv[1:] == ['--run']:
        subprocess.run(['sh','tools/weights_compile.sh','primality_speed.cpp','primality_speed'],check=True)
        for part in ('large', 'small'):
            data = subprocess.check_output(['build/primality_speed',part])
            (RESULTS / f'primality_speed_{part}.csv').write_bytes(data)
    elif sys.argv[1:]:
        raise SystemExit('Usage: python3 primality_speed.py [--run]')
    rows = summarize()
    with (RESULTS/'primality_speed.csv').open('w',newline='') as f:
        w = csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r['p'],r['truth'],*(f"{r[m+'_us']:.6g}" for m in METHODS),f"{r['tensor_over_ll_fold']:.6g}")

if __name__=='__main__':
    main()
