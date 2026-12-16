"""Exact interval queries for the fixed paired family. Small research prototype.

The search does not use prime labels, a precomputed list, or Center.evaluate().
The bit length of the shared modulus is approximately the sum of the input
bit lengths. A logarithmic number of probes does not give logarithmic work.
"""
from dataclasses import dataclass
from math import gcd, prod
from paired_generator import Center


def height(k):
    return 6*k+3


def advance(x, steps, modulus):
    if steps<0:raise ValueError('negative step count')
    for _ in range(steps):
        x=(x*x-2)%modulus
    return x


def check_bounds(a,b):
    if type(a) is not int or type(b) is not int or not 1<=a<=b:
        raise ValueError('require positive integer bounds a <= b')


@dataclass(frozen=True)
class Probe:
    through: int
    hit: bool
    extra_steps: int


@dataclass(frozen=True)
class SearchResult:
    k: int | None
    primes: tuple
    probes: tuple
    setup_steps: int
    modulus_bits: int

    @property
    def steps(self):
        return self.setup_steps+sum(q.extra_steps for q in self.probes)


class Window:
    """One block with a common guaranteed bound on the possible factors."""
    def __init__(self,a,b):
        check_bounds(a,b)
        if b>=2*a:raise ValueError('a single window needs b < 2*a')
        self.a=a
        self.b=b
        self.modulus=prod(Center.family(k).product() for k in range(a,b+1))
        self.start=height(a)-1
        self.state=advance(Center.family(a).seed(self.modulus),self.start,self.modulus)
        self.base=gcd(self.state-2,self.modulus)

    def prefix(self,m):
        """Product of all prime neighbors from a through m, inclusive."""
        if type(m) is not int or not self.a<=m<=self.b:raise ValueError('outside window')
        y=advance(self.state,height(m)-self.start,self.modulus)
        return gcd(y-2,self.modulus)//self.base

    def first(self):
        # Include a sentinel b+1 meaning empty. Never probe that sentinel.
        low,high=self.a,self.b+1
        pos,x=self.start,self.state
        product=1
        probes=[]
        while low<high:
            m=(low+high)//2
            target=height(m)
            y=advance(x,target-pos,self.modulus)
            g=gcd(y-2,self.modulus)
            hit=g>self.base
            probes.append(Probe(m,hit,target-pos))
            if hit:
                high,product=m,g//self.base
            else:
                low=m+1
                pos,x=target,y
        k=None if low==self.b+1 else low
        primes=()
        if k is not None:
            t=Center.family(k).t()
            primes=tuple(q for q in (t-1,t+1) if product%q==0)
            if not primes or prod(primes)!=product:raise ArithmeticError('unexpected prefix')
        return SearchResult(k,primes,tuple(probes),self.start,self.modulus.bit_length())


def search(a,b):
    """Return the first successful pair and which of its neighbors are prime.

    Wider intervals are partitioned into successive certified windows.
    """
    check_bounds(a,b)
    while a<=b:
        end=min(2*a-1,b)
        ans=Window(a,end).first()
        if ans.k is not None:return ans.k,ans.primes
        a=end+1
    return None,()


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('low',type=int)
    parser.add_argument('high',type=int)
    args=parser.parse_args()
    check_bounds(args.low,args.high)
    lo=args.low
    while lo<=args.high:
        hi=min(2*lo-1,args.high)
        ans=Window(lo,hi).first()
        print(f'Window {lo} to {hi}, {ans.modulus_bits} bits, {ans.steps} trace steps including setup')
        for q in ans.probes:
            print(f'  Any prime from {lo} through {q.through}?', 'yes' if q.hit else 'no')
        if ans.k is not None:
            print('First successful k',ans.k)
            for prime in ans.primes:
                if prime.bit_length()<12000:print('Prime',prime)
                else:print('Prime neighbor',prime-Center.family(ans.k).t())
            break
        lo=hi+1
    else:print('No prime in the interval')
