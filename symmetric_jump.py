"""An eight-dimensional cyclic tensor with simultaneous primality witnesses."""
from math import gcd
from study_twin import jacobi
from jump_study import RECORD,write,multiply,norm
from twin_tensor import iterate,trace


def small_jacobi(x,n):
    """(x / (9*2^n-1)) by reciprocity, n>=3."""
    s=-1 if x<0 else 1
    x=abs(x)
    if not x:return 0
    while x%2==0:x//=2
    return s*(-1 if x%4==3 else 1)*jacobi((9*pow(2,n,x)-1)%x,x)


def linear_symbol(c,d,n):
    """(c + d*sqrt(2) / N), where the signed root is 3*2^((n+1)/2)."""
    if n<5 or n%2==0 or c not in [7,11] or not d or gcd(c,d)!=1:raise ValueError
    # x=|c+d*A|. For these parameters |d*A|>c.
    s=1 if d>0 else -1
    x8=(s*c)%8
    # 2*d^2*N = A^2*d^2-2*d^2 = c^2-2*d^2 mod x.
    v=c*c-2*d*d
    assert v%2
    m=abs(v)
    r=s*(c+3*d*pow(2,(n+1)//2,m))%m
    reciprocity=-1 if x8%4==3 else 1
    two=-1 if x8 in (3,5) else 1
    neg=reciprocity if v<0 else 1
    flip=reciprocity if m%4==3 else 1
    return s*reciprocity*two*neg*flip*jacobi(r,m)


def signs(n,d):
    return ([(small_jacobi(11+u,n),small_jacobi(7+u,n)) for u in (0,2*d,-2*d)]
            +[(linear_symbol(11,t,n),linear_symbol(7,t,n)) for t in (d,-d)])


def select(n,limit=100000):
    if n<13 or n%30!=13:raise ValueError
    for d in range(1,limit+1):
        if gcd(77,d)==1 and all(s==(-1,1) for s in signs(n,d)):
            return d
    raise ValueError("no coefficient in range")


def base_vector(d,N):
    u=[9,d,0,0,0,0,0,d]
    x=[2]+[0]*7
    y=u
    for _ in range(8):
        p=multiply(y,u,N)
        x,y=y,[(a-b)%N for a,b in zip(p,x)]
    return y


def fixture(n):
    N=(9<<n)-1
    d=select(n)
    A=3<<((n+1)//2)
    pairs=[(jacobi(11+u,N),jacobi(7+u,N)) for u in [0,2*d,-2*d,d*A,-d*A]]
    if pairs!=signs(n,d):raise ArithmeticError("reciprocity")
    v=base_vector(d,N)
    for j in range(n-2):
        v=multiply(v,v,N)
        v[0]=(v[0]-2)%N
    det=gcd(norm(v,N),N)
    prime=iterate(345946302,n-2,N)==0
    if (not any(v))!=prime or det!=(N if prime else 1):
        raise ArithmeticError("kernel criterion")
    for t in [0,2*d,-2*d,d*A,-d*A]:
        if (iterate(trace(9,9+t,N),n-2,N)==0)!=prime:raise ArithmeticError("channel")
    return dict(n=n,d=d,prime=int(prime),nullity=8 if prime else 0,low=v[0]%2**64)


if __name__=='__main__':
    print("record",RECORD,select(RECORD),signs(RECORD,select(RECORD)))
    cases=[]
    for n in [*range(13,514,30),5893]:
        row=fixture(n)
        print(row,flush=True)
        cases.append(row)
    write('jump_symmetric',cases)
