"""A divisor exclusion by descent and a shared Proth order witness.

The bound calculator and the record sweep never construct a record candidate.
All actual modular powering here uses small fixtures.
"""
from dataclasses import dataclass
from functools import lru_cache
from math import gcd, lcm, prod


@dataclass(frozen=True)
class Bound:
    n: int
    bits: int
    r: int
    M: int
    L: int
    J: int


def sufficient(n, bits, r):
    """An integer-only sufficient condition uniform in positive odd k < 2**bits."""
    if n<4 or bits<1 or r<1 or 3*r>n:
        return None
    M=4*r-n
    L=(M-bits)//2-1
    if L<1:
        return None
    J=(r+L-1)//L
    if M<max(J,2)*bits+3 or M<(J+1).bit_length():
        return None
    return Bound(n,bits,r,M,L,J)


@lru_cache(maxsize=None)
def bound(n,bits):
    """First passing depth. L grows by 2 each step, so J cannot increase."""
    lo=n//4
    hi=n//3
    if not sufficient(n,bits,hi):
        raise ValueError('No quarter bound with these parameters')
    while hi>lo+1:
        mid=(hi+lo)//2
        if sufficient(n,bits,mid):
            hi=mid
        else:
            lo=mid
    return sufficient(n,bits,hi)


def cube_root(k):
    if k<0:
        raise ValueError('negative')
    a,b=0,1<<((k.bit_length()+2)//3)
    while b>a+1:
        m=(a+b)//2
        if m**3<=k:
            a=m
        else:
            b=m
    return a


def cube_case(n,k):
    return n%3==0 and cube_root(k)**3==k


def checked_product(n,ks,r):
    if n>32_768 or n<4 or n%2 or not ks or len(ks)>1024 or len(set(ks))!=len(ks):
        raise ValueError('Use a nonempty distinct small test batch with even n')
    if any(k<=0 or k%6!=1 or cube_case(n,k) for k in ks):
        raise ValueError('Need k=1 mod 6. Remove cubes when 3 divides n.')
    bits=max(ks).bit_length()
    if not sufficient(n,bits,r) or bits>n:
        raise ValueError('Depth does not have the uniform exclusion proof')
    return prod((k<<n)+1 for k in ks)


def shared_input(n,ks,r):
    """For all prime entries, g^2^(n-r) has order exactly 2^r."""
    P=checked_product(n,ks,r)
    L=lcm(*ks)
    return pow(3,L<<(n-r),P)


def classify(n,ks,r,a):
    """Any input proves the hits only. The shared_input construction decides all."""
    P=checked_product(n,ks,r)
    H=pow(a,1<<(r-1),P)+1
    G=gcd(H,P)
    hits=tuple(k for k in ks if G%((k<<n)+1)==0)
    if prod((k<<n)+1 for k in hits)!=G:
        raise ArithmeticError('unexpected proper divisor')
    return hits,G,H


def scalar(n,k):
    """Conventional base-3 Proth criterion, independent of the short bound."""
    if n<4 or n%2 or n>32768 or k<=0 or k%6!=1 or k.bit_length()>n:
        raise ValueError('outside fixture parameters')
    t=(k<<n)+1
    return pow(3,k<<(n-1),t)==t-1


def joint_ratio(n,ks,r,a):
    """Exact 2^J for two diagonal tensor losses and their product.
    Requires the divisor lemma. No residual composite or unrelated H is factored.
    """
    from fractions import Fraction
    hits,G,H=classify(n,ks,r,a)
    value=Fraction(1)
    for k in hits:
        q=(k<<n)+1
        Q=q
        while H%(Q*q)==0:
            Q*=q
        value*=Fraction(2*(q*Q+1),(q+1)*(Q+1))
    return value


def ceil_log2(value):
    """Exact ceil(log2(s)) on s>=1, with no floating point."""
    if value<1:
        raise ValueError('ratio must be at least 1')
    return ((value.numerator-1)//value.denominator).bit_length()
