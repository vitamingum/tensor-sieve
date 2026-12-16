"""Signed terminal compression and integral bounds for the next trace root.
No record-size full projection is evaluated here. See PROJECTION_LIMIT.md.
"""
from fractions import Fraction
from pathlib import Path
import csv

from twin_tensor import iterate

SEED=345946302
RECORD=136_279_843


def endpoint(n):
    if n<13 or n%30!=13:
        raise ValueError('requires n=30t+13')
    return 3<<((n+1)//2)


def decision(n,compressed=True):
    """Deterministic criterion for the minus sign on manageable inputs."""
    if n>65536:
        raise ValueError('this Python test is for small controls only')
    a=endpoint(n)
    p=(9<<n)-1
    if not compressed:
        return iterate(SEED,n-2,p)==0
    y=iterate(SEED,n-3,p)
    return y==a or y==p-a


def height(U,V=1):
    """ceil(log2(U^4 + 4 U^2 V^2 + 2 V^4))."""
    if min(U,V)<1:
        raise ValueError('positive coefficient budgets required')
    return (U**4+4*U*U*V*V+2*V**4-1).bit_length()


def excludes(n,t,D,U,V=1):
    """t arbitrary shifts, A and B of total degree <= D, coefficient sums <= U,V."""
    if n<1 or not n%2 or t<0 or D<1:
        raise ValueError('positive odd n and positive degree required')
    return (height(U,V)+13*D)*(8*D)**t<n


def capacity(n,D=1,word=1):
    """Each of numerator and denominator has coefficient sum at most word*t."""
    t=0
    while excludes(n,t+1,D,word*(t+1),word*(t+1)):
        t+=1
    return t


def compress(n,es,D,U,V=1):
    """Illustrate a short lattice vector on small instances only."""
    if not excludes(n,len(es),D,U,V) or any(e<0 or e>=n for e in es):
        raise ValueError('outside proved range')
    C=height(U,V)+13*D
    for k in range(1,(n-1)//C+1):
        ms=[(k*e+n//2)//n for e in es]
        rs=[0]+[k*e-n*m for e,m in zip(es,ms)]
        if C*k+4*D*(max(rs)-min(rs))<n:
            return k,ms
    raise ArithmeticError('lattice point missing')


def lift_check(n,es,signs,k):
    """Exact independent illustration of the norm proof for a short signed sum.
    Multiplication in Q[T]/(T^k-9*2^n). Output is the scaled determinant.
    """
    if len(es)!=len(signs) or not 1<=k<=32 or not n%2:
        raise ValueError('small exact examples only')
    m=9<<n
    mods=[(k*e+n//2)//n for e in es]
    rs=[0]+[k*e-n*v for e,v in zip(es,mods)]
    x=[Fraction(0)]*k
    for e,s,v in zip(es,signs,mods):
        q,r=divmod(-v,k)
        x[r]+=s*Fraction(2**e,m**(-q))
    def mul(a,b):
        c=[Fraction(0)]*k
        for i,u in enumerate(a):
            for j,v in enumerate(b):
                c[(i+j)%k]+=u*v*(m if i+j>=k else 1)
        return c
    y=mul(x,x)
    W=[u-4*v for u,v in zip(mul(y,y),y)]
    W[0]+=2
    # Columns of multiplication by W, exact Gaussian elimination.
    A=[[W[(i-j)%k]*(m if i<j else 1) for j in range(k)] for i in range(k)]
    det=Fraction(1)
    for i in range(k):
        index=next(j for j in range(i,k) if A[j][i])
        if index!=i:
            A[index],A[i]=A[i],A[index]
            det=-det
        pivot=A[i][i]
        det*=pivot
        for j in range(i+1,k):
            c=A[j][i]/pivot
            A[j]=[v-c*u for v,u in zip(A[j],A[i])]
    result=det*2**(-4*min(rs))*9**(4*max([0]+mods))
    assert result.denominator==1
    width=(height(sum(abs(v) for v in signs))+13)*k+4*(max(rs)-min(rs))
    assert 0<abs(result)<=1<<width
    return int(result),width


def coefficient_ratio(j,w,N):
    """Extract the d/4 frequency from a dense rank-one projector, small controls only.
    The ratio 2*c[d/4]/c[0] equals a root of X^4-4X^2+2.
    """
    from twin_tensor import projector
    if not 2<=j<=6:
        raise ValueError('small projectors only')
    a=projector(j,w,N)
    d=1<<j
    # Monic trace basis 1, V_1, ..., V_(d-1), with V_0=2 for recurrence only.
    basis=[[2],[0,1]]
    for _ in range(2,d):
        v=[0]+basis[-1]
        for i,u in enumerate(basis[-2]):
            v[i]-=u
        basis.append(v)
    target=0
    for i in range(d-1,0,-1):
        b=a[i]%N
        if i==d//4:
            target=b
        for l,c in enumerate(basis[i]):
            a[l]=(a[l]-b*c)%N
    return (2*target*pow(a[0],-1,N))%N


def controls():
    for t in range(100):
        n=30*t+13
        a=endpoint(n)
        p=(9<<n)-1
        y=iterate(SEED,n-3,p)
        hit=1 if y==a else -1 if y==p-a else 0
        if bool(hit)!=decision(n,False):
            raise ArithmeticError(n)
        yield n,hit,y%(1<<64)


if __name__=='__main__':
    out=Path(__file__).resolve().parent/'results'
    rows=list(controls())
    with (out/'tail_controls.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['n','sign_or_zero','low64'])
        w.writerows(rows)
    print('hits',[(n,s) for n,s,x in rows if s])
    print('record sparse cutoffs',[(d,capacity(RECORD,d)) for d in range(1,6)])
