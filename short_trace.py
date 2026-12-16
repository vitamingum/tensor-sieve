"""Short sufficient trace certificates for Mersenne numbers.

Only the exponent and one residue go into the verifier. The reference
generator deliberately exposes the full cost of obtaining that residue.
"""
from math import isqrt


def depth(p):
    if type(p) is not int or p < 13 or p % 2 == 0 or any(p % i == 0 for i in range(3,isqrt(p)+1,2)):
        raise ValueError('require a prime exponent at least 13')
    return 3*p//11 + 1


def steps(value, count, modulus):
    for _ in range(count):
        value=(value*value-2)%modulus
    return value


def generate(p):
    h=depth(p)
    return steps(4,p-h,(1<<p)-1)


def verify(p, witness):
    """True proves primality. False only rejects this particular witness."""
    h=depth(p)
    modulus=(1<<p)-1
    return (type(witness) is int and 0<=witness<modulus
            and steps(witness,h-2,modulus)==0)


def expand(p, witness):
    """Literal small tensor over (Z/NZ)[u]/(u^2-witness*u+1)."""
    h=depth(p)
    if h>17:raise ValueError('small audit only')
    n=(1<<p)-1

    def times(v,w):
        a,b=v
        c,d=w
        return ((a*c-b*d)%n,(a*d+b*c+witness*b*d)%n)

    entries=[(1,0)]
    axis=(0,1)
    for i in range(h):
        entries.extend([times(v,axis) for v in entries])
        if i<h-1:axis=times(axis,axis)
    return axis,len(set(entries))


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('p',type=int)
    parser.add_argument('witness',type=int,nargs='?')
    args=parser.parse_args()
    h=depth(args.p)
    witness=args.witness
    if witness is None:
        witness=generate(args.p)
        print('Generation steps',args.p-h)
    print('Witness',witness)
    print('Verification steps',h-2)
    print('Prime' if verify(args.p,witness) else 'Witness rejected')
