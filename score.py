"""Exact checks of the matrix score. This file deliberately requires known factors."""
import csv
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import cache
import json
from math import gcd, isqrt, prod
from pathlib import Path
import sys

DATA = Path(__file__).resolve().parent / "data"


def prime(n):
    """Trial division for small exponents and certificate leaves."""
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def certified_factors():
    """Check complete factorization and recursively prove each factor prime."""
    certs = json.loads((DATA / 'certificates.json').read_text())

    @cache
    def verify(q):
        if q < 10_000:
            return prime(q)
        a, factors = certs[str(q)]
        return (prod(factors) == q - 1 and pow(a, q - 1, q) == 1 and
                all(1 < r < q and verify(r) and gcd(pow(a, (q - 1)//r, q) - 1, q) == 1
                    for r in set(factors)))

    table = json.loads((DATA / 'factors.json').read_text())
    for p in range(3, 128, 2):
        if prime(p):
            factors = table[str(p)]
            if prod(factors) != (1 << p) - 1 or not all(map(verify, factors)):
                raise ValueError(f'Invalid factors for exponent {p}')
            yield p, factors


def score_ratio(factors, dimension=2):
    """Return 2**D for the matrix (2) or 2**Delta for cyclic convolution (p)."""
    if dimension < 2:
        raise ValueError('Dimension must be at least two')
    powers = [q ** factors.count(q) for q in set(factors)]
    return Fraction(prod(dimension * u for u in powers),
                    prod(1 + (dimension-1) * u for u in powers))


def split_two(n, ratio):
    """Recover the two coprime prime powers when omega(n) = 2 is known."""
    total = 4 * n / ratio - (n + 1)
    if total.denominator != 1 or total * total < 4 * n:
        raise ValueError("Not a two-component score")
    s = int(total)
    d = isqrt(s*s - 4*n)
    a, b = (s - d)//2, (s + d)//2
    if a <= 1 or a*b != n or gcd(a, b) != 1:
        raise ValueError("Inconsistent score")
    return a, b


def lucas_lehmer(p):
    """Exact deterministic test for a Mersenne number. Small exponents only."""
    if p == 2:
        return True
    if not prime(p):
        return False
    s, n = 4, (1 << p) - 1
    for _ in range(p-2):
        s = (s*s - 2) % n
    return s == 0


def audit():
    with localcontext() as ctx:
        ctx.prec = 55
        for p, factors in certified_factors():
            ratio = score_ratio(factors)
            ll = lucas_lehmer(p)
            cyclic = score_ratio(factors, p)
            if ll != (ratio < 2) or ll != (cyclic < Fraction(p, p-1)):
                raise ArithmeticError(f'Disagreement for p={p}')
            if len(set(factors)) == 2:
                split_two((1 << p) - 1, ratio)
            bits = (Decimal(ratio.numerator)/ratio.denominator).ln()/Decimal(2).ln()
            yield (p, len(set(factors)), ratio.numerator, ratio.denominator, bits,
                   cyclic.numerator, cyclic.denominator, ll)


if __name__ == '__main__':
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(('p', 'omega', 'ratio_num', 'ratio_den', 'bits',
                  'cyclic_num', 'cyclic_den', 'll_prime'))
    out.writerows(audit())
