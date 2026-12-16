"""Witness via the norm of an odd projector in the real cyclotomic algebra.

All polynomials have little-endian coefficients mod N and reduce by Z^m+1.
The real coordinate X = Z + Z^-1 is embedded in that algebra. No roots,
LL iterates or factors are inputs to the construction.
"""
from dataclasses import dataclass
from double import depth


def square(x, N):
    """Exact negacyclic square via integer packing with enough guard bits."""
    m = len(x)
    size = (2*N.bit_length()+(m-1).bit_length()+7)//8
    value = int.from_bytes(b''.join(v.to_bytes(size,'little') for v in x),'little')
    coeff = memoryview((value*value).to_bytes(2*m*size,'little'))
    def at(i):
        return int.from_bytes(coeff[i*size:(i+1)*size],'little')
    return [(at(i)-at(i+m)) % N for i in range(m)]


def shift(x):
    """Multiply by Z, leaving signs for the caller to reduce."""
    return [-x[-1]]+x[:-1]


def multiply_H(x, N):
    """H = 1 - (Z + Z^-1). A sparse three-tap linear map."""
    return [(v-l-r)%N for v,l,r in zip(x,shift(x),x[1:]+[-x[0]])]


def sign_element(n, s):
    """Compute H^((N-1)/2) in n-2 squarings and sparse maps."""
    N=(1<<n)-1
    one=[1]+[0]*((2<<s)-1)
    e=multiply_H(one,N)
    for _ in range(n-2):
        e=multiply_H(square(e,N),N)
    return e


def norm_down(y, N):
    """Norm from the Z-algebra to I=Z^d, I^2=-1, by even and odd parts."""
    while len(y)>2:
        even=square(y[::2],N)
        odd=shift(square(y[1::2],N))
        y=[(a-b)%N for a,b in zip(even,odd)]
    return tuple(y)


@dataclass(frozen=True)
class Result:
    real: int
    imag: int
    rank_mod_N: int

    def trace(self,N):
        return 2*self.real%N


def contract(e, N):
    """Contract a conjugation-invariant odd selector, or return None if E² != 1."""
    if len(e)<4 or len(e)&(len(e)-1) or N%4!=3:
        raise ValueError('Need 2d a power of two and N = 3 mod 4')
    one=[1]+[0]*(len(e)-1)
    if any((e[j]+e[-j])%N for j in range(1,len(e))):
        raise ValueError('Selector must be invariant under Z -> Z^-1')
    if square(e,N)!=one:
        return None
    inv2=(N+1)//2
    P=[(a-b)*inv2%N for a,b in zip(one,e)]
    y=[(a-b+c)%N for a,b,c in zip(one,P,shift(P))]
    real,imag=norm_down(y,N)
    if (real*real+imag*imag)%N!=1 or norm_down(e,N)!=(N-1,0):
        raise ArithmeticError('Norm conditions failed')
    return Result(real,imag,(len(e)//2*P[0])%N)


def construct(n, s=None, max_dimension=1<<14):
    target=depth(n)
    s=target if s is None else s
    if not 1<=s<=target or s>=max_dimension.bit_length():
        raise ValueError('Explicit tensor exceeds dimension budget or is empty')
    return contract(sign_element(n,s),(1<<n)-1)


def check_trace(a, s, N):
    for _ in range(s):
        a=(a*a-2)%N
    return a==0


def jacobi(a, n):
    """Binary Jacobi symbol for n odd and positive."""
    if n<1 or n%2==0:
        raise ValueError('Positive odd denominator required')
    a%=n
    value=1
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5):
                value=-value
        if n%4==a%4==3:
            value=-value
        a,n=n%a,a
    return value if n==1 else 0


def pair_power(t, N):
    """Euler sign of -1-X in R[X]/(X^2-(2+t)), directly in two coordinates."""
    b=(t+2)%N
    u,v=N-1,N-1
    for _ in range(N.bit_length()-2):
        # E -> E^2*(-1-X)
        c,d=(u*u+b*(v*v%N))%N, 2*u*v%N
        u,v=(-c-b*d)%N,(-c-d)%N
    return u,v


@dataclass(frozen=True)
class Lift:
    a: int
    levels: int
    rejected: bool
    squarings: int
    failure: str


def lift(n, direct=False, levels=None):
    """Select a single branch of the tensor using relative norms.

    The direct mode powers the 2D tensor. The cheaper mode uses the field
    square-root formula and the Jacobi symbol to get the same branch on primes.
    Failure of a necessary condition for prime N proves compositeness, provided
    n is in the indicated domain. A successful short diagnostic alone is inconclusive.
    """
    s=depth(n)
    levels=s if levels is None else levels
    if not 1<=levels<=s:
        raise ValueError('Bad number of levels')
    N=(1<<n)-1
    t=0
    count=0
    for j in range(1,levels+1):
        b=(2+t)%N
        if direct:
            u,v=pair_power(t,N)
            count+=n-2
            if u or (b*v*v)%N!=1:
                return Lift(t,j-1,True,count,'sign')
            child=-b*v%N
        else:
            if j==1:
                child=1<<((n+1)//2)
            else:
                child=pow(b,1<<(n-2),N)
                count+=n-2
            if (child*child)%N!=b:
                return Lift(t,j-1,True,count,'root')
            if jacobi(-1-child,N)!=-1:
                child=N-child
        if jacobi(-1-child,N)!=-1:
            return Lift(t,j-1,True,count,'branch')
        t=child
    return Lift(t,levels,False,count,'')


def rank_one_coeffs(a, s, N, m):
    """First m Fourier coefficients of the projector onto the trace a."""
    if not 0<=m<=2<<s:
        raise ValueError('Requested too many coefficients')
    scale=pow(2<<s,-1,N)
    x,y=2,a
    for _ in range(m):
        yield x*scale%N
        x,y=y,(a*y-x)%N


def matrix_rank(values, width, p):
    """Rank of the row-major reshaping over a prime field."""
    if len(values)%width:
        raise ValueError('Incompatible side length')
    basis={}
    for k in range(0,len(values),width):
        row=values[k:k+width]
        for i,x in enumerate(row):
            if not x:
                continue
            if i in basis:
                row[i:]=[(a-x*b)%p for a,b in zip(row[i:],basis[i])]
            else:
                inv=pow(x,-1,p)
                basis[i]=[v*inv%p for v in row[i:]]
                break
    return len(basis)


def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n',type=int,help='prime Mersenne exponent, at least 13')
    parser.add_argument('--method',choices=('explicit','pair','scalar'),default='scalar')
    args=parser.parse_args()
    n=args.n
    if n>8191:
        parser.error('This local demonstration is bounded at 8191 bits')
    try:
        s=depth(n)
        N=(1<<n)-1
        if args.method=='explicit':
            result=construct(n)
            if result is None:
                print('Failed the necessary sign identity for a prime.')
                return
            a=result.trace(N)
            print(f'Selected {result.rank_mod_N} of {1<<s} roots')
        else:
            result=lift(n,direct=args.method=='pair')
            if result.rejected:
                print(f'Failed a necessary condition for a prime at level {result.levels+1}.')
                return
            a=result.a
    except ValueError as exc:
        parser.error(str(exc))
    if not check_trace(a,s,N):
        raise ArithmeticError('Invalid witness')
    print(f'n={n}  s={s}  a={a}')
    print('Verified zero residue. Primality inference uses Niwa v2, Corollary 2.')


if __name__=='__main__':
    main()
