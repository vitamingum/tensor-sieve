"""Known-factor replay. Uses q as an oracle and cannot reject an unknown candidate."""
from collections import Counter
from functools import cache
from pathlib import Path
from math import gcd, prod
import csv
import json
import sys

from matrix_screen import trace
from score import prime

DATA = Path(__file__).resolve().parent / 'data'
# Simulated cutoffs. The split is descriptive because we examined both halves.
BOUNDS = {'std': (500_000, 15_000_000), 'deep': (2_000_000, 35_000_000),
          'wider': (2_000_000, 100_000_000)}
TRACES = (3, 4, 5, 6, 7, 8, 9, 10)
TF = 2**78


def verified_sample():
    certs = json.loads((DATA/'primenet_certificates.json').read_text())

    plus = json.loads((DATA/'primenet_plus.json').read_text())

    @cache
    def verify(q):
        if q < 10000:
            return prime(q)
        a, fs = certs[str(q)]
        return (prod(fs)==q-1 and pow(a,q-1,q)==1
                and all(1 < r < q and verify(r) and gcd(pow(a,(q-1)//r,q)-1,q)==1
                        for r in set(fs)))

    with (DATA/'primenet_148m.csv').open() as f:
        for row in csv.DictReader(f):
            p, q = int(row['p']), int(row['q'])
            if not (prime(p) and verify(q) and pow(2,p,q)==1 and q.bit_length()<p
                    and (q-1)%(2*p)==0):
                raise ValueError('Invalid Mersenne factor',p,q)
            fp = plus[str(q)]
            if prod(fp) != q+1 or not all(map(verify, fp)):
                raise ValueError('Invalid q+1 factors')
            yield p, q, certs[str(q)][1], fp


ALTS = (5, 7, 11, 13, 17, 19, 23, 29)


def candidate_orders(p, factors, b1, b2, multiplier=1):
    """Intersect the chosen exponent with q±1, then try one prime <= B2."""
    g, extra = 1, []
    for r, e in Counter(factors).items():
        exp = (r==2) + (r==p)
        if multiplier <= 0:
            raise ValueError('Expected a positive multiplier')
        while multiplier % r == 0:
            exp += 1
            multiplier //= r
        k = r
        while k <= b1 and exp < e:
            k *= r
            exp += 1
        g *= r**min(e,exp)
        if exp < e and r <= b2:
            extra.append(r)
    return [g] + [g*r for r in extra]


def stage(candidates, is_one):
    for i,k in enumerate(candidates):
        if is_one(k):
            return 1 if i==0 else 2
    return 0


def replay_one(p, q, minus, plus, bounds):
    orders = {-1: candidate_orders(p,plus,*bounds), 1: candidate_orders(p,minus,*bounds)}
    linear = {a:stage(orders[1], lambda k: pow(a,k,q)==1) for a in (3,)+ALTS}
    matrix = {}
    for a in TRACES:
        chi = pow(a*a-4,(q-1)//2,q)
        if chi not in (1,q-1):
            raise ValueError('Repeated eigenvalue')
        sign = 1 if chi==1 else -1
        matrix[a] = sign*stage(orders[sign], lambda k: trace(a,k,q)==2)
    return linear, matrix


def replay():
    for i, (p, q, minus, plus) in enumerate(verified_sample()):
        row = dict(p=p, q=q, split='first' if i<500 else 'second', tf=int(q<TF))
        for name, bounds in BOUNDS.items():
            linear, matrix = replay_one(p,q,minus,plus,bounds)
            for method, values in [('base',linear),('trace',matrix)]:
                for a,s in values.items():
                    row[f'{name}_{method}{a}'] = s
            orders = candidate_orders(p, minus, *bounds, multiplier=900)
            row[name+'_power900'] = stage(orders, lambda k: pow(3,k,q)==1)
        yield row


def summary(rows):
    for name in BOUNDS:
        for half in ('first','second','all'):
            sample = [r for r in rows if (half=='all' or r['split']==half) and not int(r['tf'])]
            survivors = [r for r in sample if not int(r[name+'_base3'])]
            def count(method, vals, sign=0):
                return sum(any((x := int(r[f'{name}_{method}{a}'])) and
                               (not sign or sign*x>0) for a in vals) for r in survivors)
            hits = [count('trace',(a,)) for a in TRACES]
            print(name,half, 'postTF',len(sample), 'P-1 hits',len(sample)-len(survivors),
                  'misses',len(survivors), 'extra bases',count('base',ALTS),
                  'trace',count('trace',TRACES),'inert',count('trace',TRACES,-1),
                  'split',count('trace',TRACES,1),'by trace',hits,
                  'x900',count('power',(900,)))


if __name__ == '__main__':
    if sys.argv[1:] == ['--summary']:
        summary(list(csv.DictReader(sys.stdin)))
    else:
        data = list(replay())
        out = csv.DictWriter(sys.stdout, fieldnames=list(data[0]), lineterminator='\n')
        out.writeheader()
        out.writerows(data)
