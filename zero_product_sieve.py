"""Generate the nonzero-input, zero-output slices of multiplication tensors.

Each ordered pair a*b=n, a,b>1, paints a rectangle of multiples of a
against multiples of b. The union is the zero slice Z_n. Indeed, if n|xy,
take a=gcd(n,x) and b=n/a. Then b|y, and 0<x,y<n excludes a=1,n.

For an exact rank decomposition, group rows by gcd(n,x)=a instead.
Each group has the row [b|y]. These rows are independent over any field:
choose the row x=n/b and column y=b for each proper divisor 1<b<n,
in ascending b order. The resulting submatrix [b_i|b_j] is triangular
with ones on its diagonal. Thus rank(Z_n) is the number of ordered pairs.
"""
from math import isqrt
import argparse


def product_sieve(upper, through=None):
    """Enumerate the smaller factors once. Return pairs and coverage limit."""
    if upper < 2 or (through is not None and through < 1):
        raise ValueError('require upper >= 2 and through >= 1')
    limit = isqrt(upper) if through is None else min(through, isqrt(upper))
    pairs = [[] for _ in range(upper + 1)]
    for a in range(2, limit + 1):
        for b in range(a, upper // a + 1):
            pairs[a * b].append((a, b))
    return pairs, limit


def status(n, pairs, limit):
    if pairs[n]:
        return 'composite'
    return 'prime' if n < (limit + 1) ** 2 else 'unresolved'


def ordered(pairs):
    for a, b in pairs:
        yield a, b
        if a != b:
            yield b, a


def paint(n, pairs):
    """Materialize just one small slice, with column y stored in bit y-1."""
    rows = [0] * (n - 1)
    for a, b in ordered(pairs):
        mask = sum(1 << (y - 1) for y in range(b, n, b))
        for x in range(a, n, a):
            rows[x - 1] |= mask
    return rows


def rank_mod_two(rows):
    pivots = {}
    for row in rows:
        while row:
            bit = row.bit_length() - 1
            if bit not in pivots:
                pivots[bit] = row
                break
            row ^= pivots[bit]
    return len(pivots)


def audit(upper):
    pairs, limit = product_sieve(upper)
    prime_count = 0
    for n in range(2, upper + 1):
        direct = [sum(1 << (y-1) for y in range(1, n) if x*y % n == 0)
                  for x in range(1, n)]
        expected = sum(1 for _ in ordered(pairs[n]))
        if paint(n, pairs[n]) != direct or rank_mod_two(direct) != expected:
            raise ArithmeticError(f'slice or rank mismatch at {n}')
        if (status(n, pairs, limit) == 'prime') != (not any(direct)):
            raise ArithmeticError(f'verdict mismatch at {n}')
        prime_count += int(expected == 0)
    return prime_count


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Small product sieve and rank check')
    parser.add_argument('upper', type=int, nargs='?', default=49)
    parser.add_argument('--through', type=int)
    parser.add_argument('--audit', action='store_true', help='Check every cell with direct multiplication')
    args = parser.parse_args()
    pairs, limit = product_sieve(args.upper, args.through)
    print('Smaller factors covered through', limit)
    for label in ('prime', 'unresolved', 'composite'):
        print(label, [n for n in range(2, args.upper+1) if status(n, pairs, limit) == label])
    if args.audit:
        print('Full independent check through', args.upper, 'found', audit(args.upper), 'primes')
