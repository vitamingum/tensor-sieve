"""Top-down projection in the Mersenne trace algebra. Pure integer reference."""
import argparse
from dataclasses import dataclass
from double import depth
from tensor_witness import jacobi


def trace(a,j,N):
    """V_j(a) and V_(j+1)(a). Work is linear in the bit length of j."""
    if j<0:
        raise ValueError('negative trace index')
    u,v=2,a%N
    for b in bin(j)[2:]:
        w=(u*v-a)%N
        if b=='1':
            u,v=w,(v*v-2)%N
        else:
            u,v=(u*u-2)%N,w
    return u,v


def fold(a,n,k):
    """k exact trace doublings. A product is reduced by a single end-around carry."""
    N=(1<<n)-1
    a%=N
    for _ in range(k):
        y=a*a
        a=(y&N)+(y>>n)-2
        if a<0:
            a+=N
        elif a>=N:
            a-=N
    return a


@dataclass(frozen=True)
class Projector:
    """A candidate real projector. The boundary is checked separately."""
    n:int
    s:int
    a:int

    def __post_init__(self):
        if not 1<=self.s<=self.n-2 or not 0<=self.a<(1<<self.n)-1:
            raise ValueError('bad level')

    @property
    def N(self):
        return (1<<self.n)-1

    def first_pair(self):
        # 1/(2d)=2^(n-s-1) mod N. The second multiplication is a rotation.
        j=self.s+1
        return 1<<(self.n-self.s), (self.a>>j)|((self.a&((1<<j)-1))<<(self.n-j))

    def coeff(self,j):
        if not 0<=j<(2<<self.s):
            raise ValueError('index outside array')
        return trace(self.a,j,self.N)[0]*(1<<(self.n-self.s-1))%self.N

    def descend(self,k=1):
        if not 0<=k<self.s:
            raise ValueError('bad decimation')
        return Projector(self.n,self.s-k,fold(self.a,self.n,k))

    def boundary(self):
        """Constant and linear coefficients of (1-aZ+Z²)(2d)P mod Z^(2d)+1."""
        x,y=trace(self.a,1<<self.s,self.N)
        return x*x%self.N, x*(y-self.a*x)%self.N

    def verify(self):
        if self.s<depth(self.n):
            raise ValueError('insufficient witness depth')
        return fold(self.a,self.n,self.s)==0


def top(n,seed=10):
    depth(n)  # Includes the prime-exponent check.
    N=(1<<n)-1
    if jacobi(seed-2,N)!=1 or jacobi(seed+2,N)!=-1:
        raise ValueError('initial trace fails the two symbol conditions')
    return Projector(n,n-2,seed%N)


def construct(n,seed=10):
    start=top(n,seed)
    return start.descend(start.s-depth(n))


def explicit_matrix(n,s,a):
    """Twisted Hankel matrix of the coefficient string. Only for small fixtures."""
    if s>6:
        raise ValueError('fixture too large')
    candidate=Projector(n,s,a)
    m=2<<s
    arr=[candidate.coeff(i) for i in range(m)]
    arr.extend([-v%candidate.N for v in arr])
    return [arr[k:k+m] for k in range(m)]


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('n',type=int,help='odd prime exponent, 13 through 20000')
    cli.add_argument('--seed',type=int,default=10)
    args=cli.parse_args()
    if not 13<=args.n<=20000:
        cli.error('reference mode is for small checks only')
    try:
        r=construct(args.n,args.seed)
    except ValueError as exc:
        cli.error(str(exc))
    if r.verify():
        print(f'M({r.n}) witness at depth {r.s}, a={hex(r.a)}')
        print('Zero verified. Quarter-length inference uses Niwa v2, Corollary 2.')
    else:
        print('Composite by failure from a seed with both required Jacobi symbols.')
