"""Exponent-aware rank-two trace seeds. All routines local and exact."""
from math import gcd
from score import prime, lucas_lehmer
from tensor_witness import jacobi


def signed_p(p):
    return p if p % 4 == 1 else -p


def gauss(p):
    """A small reference implementation of the QR mask in gauss_probe.cpp."""
    if not 3 <= p <= 100_000 or not prime(p):
        raise ValueError("small odd prime required")
    mask = sum(1 << (j*j % p) for j in range(1, p//2+1))
    return (1+2*mask) % ((1 << p)-1)


def small_symbol(x, p):
    """Jacobi(x,2**p-1) by reciprocity, with no p-bit operand needed."""
    if p < 3:
        raise ValueError("p >= 3 required")
    if x == 0:
        return 0
    sign = -1 if x < 0 else 1
    x = abs(x)
    x //= x & -x
    if x % 4 == 3:
        sign = -sign
    return sign * jacobi(pow(2, p, x)-1, x)


def mersenne_symbol(a, b):
    """Jacobi(M_a, M_b) using the Euclidean algorithm on the exponents."""
    if b < 1 or a < 0:
        raise ValueError("invalid exponents")
    a %= b
    sign = 1
    while a > 1:
        sign = -sign
        a, b = b % a, a
    return sign if a == 1 or b == 1 else 0


def double_symbols(k):
    """Character pair for b-2, b+2. k is small, p=M_k can be very large."""
    if k < 3 or k % 2 == 0:
        raise ValueError("odd k >= 3 required")
    p = (1 << k)-1
    ell = (p+k)//2
    minus = mersenne_symbol(ell, p)
    plus = minus * mersenne_symbol(k, p)
    return minus, plus


def plan(p, h=1):
    """For proven prime p>=13 and 1<=h<N. Return (signed seed, J, last index).
    J=+1 skips the route, J=0 gives a gcd. No p-bit integer is needed.
    """
    if p < 13 or p % 2 == 0 or h < 1 or h.bit_length()>p or (h.bit_length()==p and h+1==1<<p):
        raise ValueError("need prime p>=13 and 1<=h<N")
    u = signed_p(p)*h*h
    J = small_symbol(u-1, p)
    deadline = p-3 if J == -1 else None
    if h == 1 and (p & (p+1)) == 0:
        # Since p is prime, k is prime. The first k here is 5.
        k = p.bit_length()
        if double_symbols(k) != (-1, 1) or J != -1:
            raise ArithmeticError("double Mersenne character mismatch")
        deadline = p-4
    return 4*u-2, J, deadline


def first_zero(x, p, last):
    if not 0 <= last < p or p > 100_000:
        raise ValueError("outside local experiment")
    N = (1 << p)-1
    x %= N
    for i in range(last+1):
        if x == 0:
            return i
        if i < last:
            x = (x*x-2) % N
    return None


def decide(p, h=1):
    """Unconditional primality decision. A short hit or split trace uses ordinary LL."""
    if p > 100_000 or not prime(p):
        raise ValueError("small prime exponent required")
    a, J, last = plan(p, h)
    if J == 0:
        u = signed_p(p)*h*h
        g = gcd(u-1, (1 << p)-1)
        if 1 < g < (1 << p)-1:
            return False, 'factor', g
    if J == -1:
        j = first_zero(a, p, last)
        if j is None:
            return False, 'deadline', last
        if j+2 > p//2:
            return True, 'order', j
    return lucas_lehmer(p), 'LL fallback', p-2


if __name__ == '__main__':
    import sys
    for p in (map(int, sys.argv[1:]) if sys.argv[1:] else [17,31,127,8191]):
        print(p, decide(p), plan(p))
