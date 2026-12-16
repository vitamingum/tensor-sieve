"""Small exact experiment on determinant collisions after trial factoring and P-1."""
import csv
from math import gcd, lcm
import sys
from time import perf_counter_ns

from score import prime

TF_LIMIT = 1 << 16
B1 = 31
BASE_EXP = 2 * lcm(*range(1, B1 + 1))
D = 30
BABIES = tuple(j for j in range(1, D//2) if gcd(j, D) == 1)
ROWS = 16


def trial(p, limit=TF_LIMIT):
    """Return a proper divisor through limit or 0. Caller supplies an odd prime p."""
    for q in range(2*p + 1, limit + 1, 2*p):
        if q % 8 in (1, 7) and q.bit_length() < p and pow(2, p, q) == 1:
            return q
    return 0


def proper(g, n):
    return g if 1 < g < n and n % g == 0 else 0


class Grid:
    """Stream the diagonal of diag(x^((kD)^d)) tensor I - I tensor diag(x^(j^d))."""

    def __init__(self, x, n, degree):
        if degree < 2 or degree % 2:
            raise ValueError('Use an even degree')
        self.n = n
        self.babies = [pow(x, j**degree, n) for j in BABIES]
        # The r-th forward difference of k**degree at k=0 initializes
        # the r-th accumulator. Multiplication advances one level of powers.
        base = pow(x, D**degree, n)
        diff = [k**degree for k in range(degree + 1)]
        self.state = []
        while diff:
            self.state.append(pow(base, diff[0], n))
            diff = [b-a for a, b in zip(diff, diff[1:])]

    def advance(self):
        s = self.state
        for i in range(len(s)-1):
            s[i] = s[i] * s[i+1] % self.n
        return s[0]

    def probe(self, rows):
        """Return a proper divisor or zero, which always means inconclusive."""
        # Save only one value per row for the case where the GCD saturates.
        giants = [self.advance() for _ in range(rows)]
        acc = 1
        for a in giants:
            for b in self.babies:
                acc = acc * (a-b) % self.n
        g = gcd(acc, self.n)
        if g == self.n:
            for a in giants:
                for b in self.babies:
                    g = gcd(a-b, self.n)
                    if 1 < g < self.n:
                        return g
            return 0
        return proper(g, self.n)


def prefilter(p, n):
    if q := trial(p):
        return 'trial', q, 0, None
    x = pow(3, p * BASE_EXP, n)
    if q := proper(gcd(x-1, n), n):
        return 'pm1_stage1', q, 0, None
    grid = Grid(x, n, 2)
    if q := grid.probe(ROWS):
        return 'pm1_stage2', q, 0, None
    return 'survived', 0, x, grid


def prp(p, n):
    """Base-3 probable-prime test, full p squarings. Passing does not prove primality."""
    x = 3
    for _ in range(p):
        t = x*x
        x = (t & n) + (t >> p)
        if x >= n:
            x -= n
    return x == 9 % n


def experiment(lo=127, hi=4096):
    for p in range(max(3, lo | 1), hi+1, 2):
        if not prime(p):
            continue
        n = (1 << p) - 1
        status, q, x, grid = prefilter(p, n)
        row = {'p': p, 'baseline': status, 'divisor': q}
        if status == 'survived':
            # Independent alternatives, always using the same stage-1 output.
            # "wide" resumes the existing degree-2 state and adds 32 more rows.
            methods = {'wide': lambda: grid.probe(2*ROWS),
                       'fourth': lambda: Grid(x, n, 4).probe(ROWS),
                       'sixth': lambda: Grid(x, n, 6).probe(ROWS)}
            order = list(methods)
            shift = (p//2) % len(order)
            for name in order[shift:] + order[:shift]:
                start = perf_counter_ns()
                g = methods[name]()
                row[name + '_ns'] = perf_counter_ns() - start
                if g and not (1 < g < n and pow(2, p, g) == 1):
                    raise ArithmeticError(f'Invalid witness for {p}')
                row[name] = g
            start = perf_counter_ns()
            row['prp_pass'] = prp(p, n)
            row['prp_ns'] = perf_counter_ns() - start
        yield row


def summary(rows):
    survivors = [r for r in rows if r['baseline'] == 'survived']
    print(len(rows), 'exponents;', len(survivors), 'survivors')
    for name in ['trial','pm1_stage1','pm1_stage2']:
        print(name, sum(r['baseline'] == name for r in rows))
    total = sum(int(r['prp_ns']) for r in survivors)
    print(f'PRP-only time on survivors {total/1e9:.3f} s')
    for name in ['wide','fourth','sixth']:
        hits = [r for r in survivors if int(r[name])]
        cost = sum(int(r[name+'_ns']) for r in survivors)
        avoided = sum(int(r['prp_ns']) for r in hits)
        print(f'{name:8} {len(hits)} hits, {cost/1e9:.3f} s cost, '
              f'{avoided/1e9:.3f} s avoided, {(avoided-cost)/total:+.2%} net saved')


if __name__ == '__main__':
    if sys.argv[1:] == ['--summary']:
        summary(list(csv.DictReader(sys.stdin)))
    else:
        fields = ['p', 'baseline', 'divisor', 'wide', 'fourth', 'sixth', 'prp_pass',
                  'wide_ns', 'fourth_ns', 'sixth_ns', 'prp_ns']
        writer = csv.DictWriter(sys.stdout, fieldnames=fields, lineterminator='\n')
        writer.writeheader()
        writer.writerows(experiment())
