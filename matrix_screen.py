"""Cyclic block determinant experiment. No primality decisions from a miss."""
from math import gcd
from screen import BABIES, ROWS, D, BASE_EXP, proper


def trace(a, n, modulus):
    """V_n(a) = tr([[a,-1],[1,0]]**n) by binary doubling."""
    if n < 0:
        raise ValueError(n)
    v, w = 2, a % modulus
    for digit in bin(n)[2:]:
        joint = (v*w - a) % modulus
        if digit == '1':
            v, w = joint, (w*w - 2) % modulus
        else:
            v, w = (v*v - 2) % modulus, joint
    return v


def stage2(v, modulus, rows=ROWS):
    """Paired traces V_{D*i}(v) = V_j(v), including recovery on saturation."""
    small = []
    y, z = 2, v
    for j in range(1, max(BABIES)+1):
        if j in BABIES:
            small.append(z)
        y, z = z, (z*v-y) % modulus
    step = trace(v, D, modulus)
    old, now = 2, step
    acc = 1
    giants = []
    for i in range(rows):
        giants.append(now)
        for b in small:
            acc = acc * (now-b) % modulus
        if i+1 < rows:
            old, now = now, (step*now-old) % modulus
    g = gcd(acc, modulus)
    if g != modulus:
        return proper(g, modulus)
    for h in giants:
        for b in small:
            if g := proper(gcd(h-b, modulus), modulus):
                return g
    return 0


def probe(p, modulus, a=4):
    v = trace(a, p * BASE_EXP, modulus)
    if g := proper(gcd(2-v, modulus), modulus):
        return g
    return stage2(v, modulus)
