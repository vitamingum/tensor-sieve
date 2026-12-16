"""Verify the exact sieve for (a * 2^17)^(2^22)+1 using Python integers."""
import argparse
import csv
from decimal import Decimal, localcontext
from pathlib import Path
from proth_batch import primes

DIR = Path(__file__).resolve().parent / 'results'
D = 1 << 22
BASES = tuple(a for a in range(46075, 46586, 2) if a % 3)


def progression():
    limit = 1 << 21
    ok = bytearray([1]) * (limit + 1)
    for p in primes(1 << 22):
        if p != 2:
            u = -pow(2*D, -1, p) % p
            if u <= limit:
                ok[u::p] = bytes((limit-u)//p+1)
    return [u*2*D+1 for u in range(1, limit+1) if ok[u]]


def digits(b):
    with localcontext() as ctx:
        ctx.prec = 60
        x = Decimal(b).log10()*D
        if min(x-int(x), int(x)+1-x) < Decimal('1e-40'):
            raise ArithmeticError('too close to a decimal boundary')
        return int(x)+1


def audit(full=False):
    qs = progression()
    assert len(qs) == 142214
    primeset = set(qs)
    least, hits = {}, []
    with (DIR/'gfn_hits.csv').open() as f:
        for a, b, q, u in list(csv.reader(f))[1:]:
            a, b, q, u = map(int, (a, b, q, u))
            assert a in BASES and b == a << 17 and q == u*2*D+1
            assert q in primeset and pow(b, D, q) == q-1
            least[a] = min(q, least.get(a, q))
            hits.append((a,q))
    assert len(hits) == len(set(hits))
    if full:
        reference = [(a,q) for q in qs for a in BASES if pow(a << 17,D,q) == q-1]
        if hits != reference:
            raise ArithmeticError('full sieve mismatch')
    return [(a,a<<17,digits(a<<17),least.get(a,''),'composite' if a in least else 'unclassified')
            for a in BASES]


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--full',action='store_true')
    args = ap.parse_args()
    rows = audit(args.full)
    with (DIR/'gfn_candidates.csv').open('w',newline='') as f:
        out = csv.writer(f)
        out.writerow(['a','b','digits','least_factor','status'])
        out.writerows(rows)
    print(len(rows),sum(bool(r[3]) for r in rows),'candidates and composites, full check',args.full)
