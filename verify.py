"""Validate the saved outputs, verify the benchmark divisor and summarize the timings."""
import csv
from pathlib import Path
from statistics import median

from score import audit, prime
from screen import trial
from tools.metal_bench import CHECK_SHA256, P, read_timing

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / 'results'


def check(condition, message):
    if not condition:
        raise ValueError(message)


def rows(file):
    with (RESULTS/file).open() as f:
        return list(csv.DictReader(f))


def lucas_mod(p, q):
    """Trace of the pth power of [[1,1],[1,0]], via Fibonacci doubling."""
    a, b = 0, 1
    for bit in bin(p)[2:]:
        a, b = a*(2*b-a) % q, (a*a+b*b) % q
        if bit == '1':
            a, b = b, (a+b) % q
    return (2*b - a) % q


def benchmark_factor():
    q = trial(P, 2*P*100 + 1)
    check(prime(P) and q == 18_900_000_127 and prime(q), 'Unexpected benchmark factor')
    check(pow(2, P, q) == 1 and q.bit_length() < P, 'Invalid divisor')
    check(lucas_mod(P, q) != 0, 'The Lucas probe should miss this factor')
    # A Fourier mode of the separate, linear P-1 twist vanishes modulo q.
    check(pow(3, 126, q) == pow(2, 119_848_006, q), 'Unexpected Fourier eigenvalue')
    print(f'M({P}) is composite. q={q}, k={(q-1)//(2*P)}, 2^p mod q=1.')


def check_hits():
    hits = rows('lucas_hits.csv')
    exponents = {int(r['p']) for r in hits}
    check(len(exponents) == len(hits) == 335, 'Unexpected Lucas hit count')
    for row in hits:
        p, q = int(row['p']), int(row['gcd'])
        check(3 <= p <= 100000 and prime(p) and prime(q) and q.bit_length() < p
              and pow(2, p, q) == 1 and lucas_mod(p, q) == 0, f'Invalid hit at {p}')
    print(f'Lucas hits {len(hits)}, largest factor {max(int(r["gcd"]) for r in hits)}')
    small = rows('screen.csv')
    check([int(r['p']) for r in small] == [p for p in range(127, 4097) if prime(p)],
          'Incomplete experiment')
    survived = set()
    for row in small:
        p = int(row['p'])
        if row['baseline'] == 'survived':
            survived.add(p)
        for name in ('divisor', 'wide', 'fourth', 'sixth'):
            g = int(row[name] or 0)
            if g:
                check(1 < g < (1 << p) - 1 and pow(2, p, g) == 1, f'Invalid {name} at {p}')
    print(f'Lucas hits among {len(survived)} small survivors: {len(survived & exponents)}')


def timings():
    logs = sorted(path for path in RESULTS.glob('*/*.log') if path.parent.name!='ll_gpu')
    for log in logs:
        read_timing(log.read_text())
    saved = sorted(RESULTS.glob('*/*.check'))
    expected = pow(3, 1 + 2**1000, 18_900_000_127)
    for record in saved:
        check(record.read_text().strip() == f'projection={expected} sha256={CHECK_SHA256}',
              f'Inconsistent checkpoint summary {record}')
    print(f'{len(logs)} PRP logs checked, {len(saved)} checkpoint summaries')
    by_name = {}
    for name in ('default', 'hybrid101'):
        group = [read_timing((RESULTS/f'validation/{i}-{name}.log').read_text()) for i in range(1, 5)]
        by_name[name] = median(group)
        print(f'{name} {group}, median {median(group):.2f} us, '
              f'{P*median(group)/86_400e6:.2f} projected days')
    print(f'Step time reduction {1-by_name["hybrid101"]/by_name["default"]:.2%}')
    for p in (19937, 19949):
        data = [r for r in rows('ll.csv') if int(r['p']) == p]
        check(all(int(r['zero_residue']) == (p == 19937) for r in data), 'Unexpected LL result')
        div, fold = (median(float(r['seconds']) for r in data if r['reduction'] == method)
                     for method in ('division', 'fold'))
        print(f'LL p={p} division {div:.4f} s, fold {fold:.4f} s, ratio {div/fold:.2f}x')


if __name__ == '__main__':
    benchmark_factor()
    audited = list(audit())
    print(f'Score checks {len(audited)}, prime results {sum(row[-1] for row in audited)}')
    check_hits()
    timings()
