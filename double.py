"""A witness for M_n primality from the 2-adic divisor bound of Niwa, Corollary 2.
All modular arithmetic here is exact. No allocation of a double Mersenne above MM13.
"""
import csv
from decimal import Decimal, localcontext
from math import gcd
import sys

from score import prime, lucas_lehmer

# First listed factors from https://www.doublemersennes.org/history.php
FACTORS = {13:338193759479, 17:231733529, 19:62914441, 31:295257526626031}


def iterate(a, steps, modulus):
    if steps < 0:
        raise ValueError("Negative step count")
    for _ in range(steps):
        a = (a*a-2) % modulus
    return a % modulus


def depth(n):
    # n=11 is a genuine counterexample. Small n have trivial direct tests.
    if n < 13 or not prime(n):
        raise ValueError("Need a proven prime exponent >= 13")
    return n//4-1


def verify_witness(n, a):
    """True proves primality subject to the cited divisor theorem. False is inconclusive."""
    # This research program only builds modest size candidates.
    if n > 1_000_000:
        raise ValueError('Outside the local arithmetic experiment')
    k = depth(n)
    return iterate(a,k,(1<<n)-1)==0


def counts(n):
    k = depth(n)
    N = (1<<n)-1
    a = iterate(4,n-2-k,N)
    val = iterate(a,k,N)
    # Enumerate one representative from each sign pair of signed 1- or 2-bit sums.
    seeds = {1<<i for i in range(n)}
    seeds.update(((1<<i) + sign*(1<<j)) % N
                 for i in range(n) for j in range(i) for sign in (1,-1))
    seeds = {min(x,N-x) for x in seeds}
    hits = [x for x in seeds if not iterate(x,k,N)]
    return (n, n-2-k, k, a, int(val==0), len(seeds), len(hits),
            min(hits,default=''), gcd(val,N))


def digit_count(n):
    with localcontext() as ctx:
        ctx.prec = 65
        return int(Decimal(2).log10()*n)+1


def double_check():
    for p in (2,3,5,7,13,17,19,31,61):
        n = (1<<p)-1
        if not lucas_lehmer(p):
            raise ArithmeticError(p)
        if p in FACTORS:
            q = FACTORS[p]
            if q.bit_length()>=n or pow(2,n,q)!=1:
                raise ArithmeticError(q)
            result = f'composite, verified divisor {q}'
        elif p<=7:
            if not lucas_lehmer(n):
                raise ArithmeticError(p)
            result = 'prime by LL'
        else:
            result = 'unresolved, size calculation only'
        print(f'MM{p} exponent {n}, digits {digit_count(n)}, {result}')
    # Try the ordinary LL prefix at the first composite double Mersenne.
    n = 8191
    k = depth(n)
    N = (1<<n)-1
    a = iterate(4,n-2-k,N)
    s = iterate(a,k,N)
    if not s or gcd(s,N)!=1:
        raise ArithmeticError('Unexpected composite case')
    print(f'MM13 failed the {k}-step witness test with the LL prefix, gcd 1')
    # Show why the exception really matters.
    if iterate(64,1,2047)!=0:
        raise ArithmeticError('Expected n=11 exception')
    print('n=11 is excluded. 64 squared minus 2 is zero modulo 2047.')


if __name__ == '__main__':
    if sys.argv[1:] == ['--double']:
        double_check()
    else:
        out = csv.writer(sys.stdout,lineterminator='\n')
        out.writerow(('n','producer','verifier','checkpoint','accepted',
                      'sparse_seeds','sparse_hits','least_sparse_hit','gcd'))
        for n in range(13,128,2):
            if prime(n):
                out.writerow(counts(n))
