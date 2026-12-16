"""Candidate and witness from the same even center t. Only integer arithmetic."""
from math import gcd,isqrt
from dataclasses import dataclass


def gaussian_mul(x,y):
    a,b=x
    c,d=y
    return a*c-b*d,a*d+b*c


def trace_fraction(j):
    """The trace of ((5+12i)/13)^j, as a pair of ordinary integers."""
    if type(j) is not int or j<=0:raise ValueError("positive exponent")
    z=(1,0)
    u=(5,12)
    power=j
    while power:
        if power&1:z=gaussian_mul(z,u)
        power//=2
        if power:u=gaussian_mul(u,u)
    return 2*z[0],13**j


@dataclass(frozen=True)
class Center:
    h: int
    j: int

    def __post_init__(self):
        if type(self.h) is not int or type(self.j) is not int:
            raise ValueError("integer parameters")
        if self.h<3 or self.j<=0 or self.j%2==0 or (self.j+2).bit_length()>self.h:
            raise ValueError("require h >= 3 and odd 1 <= j <= 2^h-3")
        if self.j*pow(2,self.h,13)%13 not in (6,7):
            raise ValueError("center must be 6 or 7 modulo 13")

    @classmethod
    def from_integer(cls,t):
        if type(t) is not int or t<=0:raise ValueError("positive integer center")
        h=(t&-t).bit_length()-1
        return cls(h,t>>h)

    @classmethod
    def family(cls,k):
        if type(k) is not int or k<1:raise ValueError("require an integer k >= 1")
        return cls(6*k+3,9)

    def t(self):
        return self.j<<self.h

    def fraction(self):
        return trace_fraction(self.j)

    def product(self):
        return (self.j*self.j << (2*self.h))-1

    def seed(self,modulus):
        """Modular Gaussian powering avoids huge unreduced integers for large j."""
        v=(1,0)
        u=(5,12)
        def product(x,y):
            a,b=gaussian_mul(x,y)
            return a%modulus,b%modulus
        e=self.j
        while e:
            if e&1:v=product(v,u)
            u=product(u,u)
            e//=2
        return (2*v[0]*pow(13,-self.j,modulus))%modulus

    def evaluate(self):
        """Return exactly the prime neighbors of this center, in increasing order."""
        c=self.product()
        trace=self.seed(c)
        for _ in range(self.h-2):
            trace=(trace*trace-2)%c
        output=gcd(trace,c)
        t=self.t()
        if output not in (1,t-1,t+1,c):raise ArithmeticError("unexpected partial divisor")
        return tuple(q for q in (t-1,t+1) if output%q==0)


def primes_to(limit):
    sieve=bytearray([1])*(limit+1)
    for p in range(2,isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p]=bytes((limit-p*p)//p+1)
    return [p for p in range(2,limit+1) if sieve[p]]


def sieve_pairs(h,j_max,limit):
    """Both neighbors survive a small-prime check. No primality claim."""
    if h<3 or h<=limit.bit_length() or j_max<1 or (j_max+2).bit_length()>h:
        raise ValueError("use h large enough and a positive range")
    keep=bytearray(j_max+1)
    for j in range(3,79,6):
        if j*pow(2,h,13)%13 in (6,7):
            keep[j::78]=bytes([1])*((j_max-j)//78+1)
    for p in primes_to(limit):
        if p==2:continue
        inverse=pow(2,-h,p)
        for r in (inverse,p-inverse):
            if r<=j_max:keep[r::p]=bytes((j_max-r)//p+1)
    return [Center(h,j) for j,b in enumerate(keep) if b]


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('center',type=int,nargs='?')
    parser.add_argument('--parts',type=int,nargs=2,metavar=('H','J'))
    parser.add_argument('--k',type=int)
    parser.add_argument('--prepare',action='store_true')
    args=parser.parse_args()
    if sum(arg is not None for arg in (args.k,args.center,args.parts))!=1:
        parser.error('give a center, --parts h j, or --k k')
    if args.k is not None:pair=Center.family(args.k)
    else:pair=Center(*args.parts) if args.parts else Center.from_integer(args.center)
    print(f'Candidates {pair.j} * 2^{pair.h} - 1 and {pair.j} * 2^{pair.h} + 1')
    print(f'Shared trace 2 Re((5+12i)^{pair.j}) / 13^{pair.j}')
    if pair.j<=100:print('Trace numerator and denominator',*pair.fraction())
    print(f'Check length {pair.h-2} squarings modulo the product')
    if args.prepare:print('Unclassified')
    else:
        result=pair.evaluate()
        print('Prime neighbors', [('-' if n<pair.t() else '+') for n in result])
        for n in result:
            if n.bit_length()<=4096:print(n)
