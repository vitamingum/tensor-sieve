"""Exact parity sieve from unordered products. No initial prime or factor list."""
from math import isqrt
from functools import lru_cache


def iroot(x,k):
    if x<0 or k<1: raise ValueError('nonnegative x, positive k')
    if k==1 or x<2:return x
    if k==2:return isqrt(x)
    lo,hi=1,1<<((x.bit_length()+k-1)//k)
    while hi-lo>1:
        mid=(lo+hi)//2
        if mid**k<=x:lo=mid
        else:hi=mid
    return lo


def unordered_mask(limit):
    """Bit n = parity of the positive pairs a<b with ab=n.
    Each integer division paints an entire row of the multiplication table.
    """
    if limit<1:raise ValueError('positive bound')
    mask=0
    for a in range(1,isqrt(limit)+1):
        count=limit//a-a
        if count:
            mask^=(((1<<(a*count))-1)//((1<<a)-1))<<(a*(a+1))
    return mask


def positions(mask):
    """Iterate set bits without copying the full mask for each bit."""
    for j,b in enumerate(mask.to_bytes((mask.bit_length()+7)//8,'little')):
        while b:
            low=b&-b
            yield 8*j+low.bit_length()-1
            b-=low


def stages(limit):
    """Generate masks before and after each independent product axis."""
    if not 1<=limit<=5_000_000:raise ValueError('dense demo accepts 1..5000000')
    state=unordered_mask(limit)
    yield 'pairs',state
    exponent=2
    while (2<<exponent)<=limit:
        # Each term uses the SAME previous mask, including the identity d=1.
        old=state
        delta=bytearray((limit+8)//8)
        for d in range(2,iroot(limit//2,exponent)+1):
            scale=d**exponent
            for pos in positions(old&((1<<(limit//scale+1))-1)):
                idx=pos*scale
                delta[idx//8]^=1<<(idx%8)
        state=old^int.from_bytes(delta,'little')
        yield 'times_d_power_'+str(exponent),state
        exponent*=2
    yield 'prime_powers',state
    # The union of all perfect powers of bases >= 2 can be cleared directly.
    to_clear=bytearray((limit+8)//8)
    for d in range(2,isqrt(limit)+1):
        w=d*d
        while w<=limit:
            to_clear[w//8]|=1<<(w%8)
            w*=d
    yield 'primes',state&~int.from_bytes(to_clear,'little')


def count_pairs(x):
    r=isqrt(x)
    return sum(x//i for i in range(1,r+1))-r*(r+1)//2


def prefix_engine():
    """Reference evaluator of the compressed recurrence. No input prime list."""
    @lru_cache(None)
    def powers(x):
        if x<2:return 0
        bit=count_pairs(x)&1
        d=2
        while d*d<=x//2:
            y=x//(d*d)
            last=isqrt(x//y)
            if (last-d)%2==0:bit^=powers(y)
            d=last+1
        return bit

    @lru_cache(None)
    def primes(x):
        if x<2:return 0
        bit=powers(x)
        for k in range(2,x.bit_length()):
            bit^=primes(iroot(x,k))
        return bit
    return powers,primes


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('upper',type=int,nargs='?',default=49)
    args=parser.parse_args()
    for name,mask in stages(args.upper):
        print(name,mask.bit_count(),list(positions(mask)) if args.upper<=150 else '')
