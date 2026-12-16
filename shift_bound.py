"""Integer-only bounds for sparse formulas for roots of F_2 = x^4-4x^2+2.
Requires odd prime p. Does not build the p-bit Mersenne number.
"""
import csv
import sys


def excluded(p, t, h, c, degree=1):
    """t relative shifts, coefficient field degree h, height budget c in bits."""
    if p < 3 or t < 0 or h not in (1, 2) or c < 1 or degree < 1:
        raise ValueError("invalid parameters")
    return c*h*(8*degree*h*p)**t < (p-1)**(t+1)


def height(u2, v2=1):
    """Upper bounds on the *squares* of the two coefficient sums."""
    if u2 < 0 or v2 < 1:
        raise ValueError("invalid sizes")
    return (u2*u2+4*u2*v2+2*v2*v2-1).bit_length()


def parameters(p, t, mixed):
    # t signed terms in numerator, denominator 1.
    return (2 if mixed else 1, height(t*t*(p if mixed else 1)))


def capacity(p, mixed):
    t = 0
    while excluded(p, t+1, *parameters(p,t+1,mixed)):
        t += 1
    return t


def compress(p, shifts, h, c):
    """Find a short vector for a modest p. Shifts are relative to the anchor."""
    if not excluded(p,len(shifts),h,c):
        raise ValueError("sufficient bound not met")
    for k in range(1,(p-2)//(h*c)+1):
        r = [0]+[(k*e+p//2)%p-p//2 for e in shifts]
        if h*(c*k+4*(max(r)-min(r))) < p-1:
            return k,[e-min(r) for e in r]
    raise ArithmeticError("no short vector")


def rows():
    for p in (31,127,521,1279,8191,19937,86243,136279841,150000001,150005299,
              (1<<31)-1,(1<<61)-1,(1<<127)-1):
        for mixed in (False,True):
            t = capacity(p,mixed)
            h,c = parameters(p,t,mixed)
            yield (p,h,t,c,parameters(p,t+1,mixed)[1])


if __name__=='__main__':
    w = csv.writer(sys.stdout,lineterminator='\n')
    w.writerow(['p','field_degree','excluded_through_terms','height_bits','next_height_bits'])
    w.writerows(rows())
