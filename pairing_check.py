"""Independent x-coordinate verification. No Weil pairing or scalar roots needed."""
from math import gcd,prod
from split_orders import orders


def xdbl(P,N):
    X,Z=P
    u=X*X%N
    v=Z*Z%N
    return ((u+v)**2%N,4*X*Z%N*(u-v)%N)


def xadd(P,Q,delta,N):
    X,Z=P
    U,V=Q
    a,b=delta
    t=(X*U+Z*V)%N
    s=(X*V-Z*U)%N
    return (b*(t*t%N)%N,a*(s*s%N)%N)


def xmul(k,P,N):
    """x-only differential ladder on y^2=x^3-x or a twist.
    The difference P must have finite nonzero coordinate at every prime.
    """
    if k<1 or gcd(P[0]*P[1],N)!=1:raise ValueError('bad ladder input')
    if k==1:return P
    A,B=P,xdbl(P,N)
    for bit in bin(k)[3:]:
        C=xadd(A,B,P,N)
        if bit=='1':A,B=C,xdbl(B,N)
        else:A,B=xdbl(A,N),C
    return A


def basis(N,c,ps,B):
    """Test that the reductions of B and iB span full c-torsion."""
    try:
        if gcd(B[0]*B[1],N)!=1:return False
        for p in ps:
            U=xmul(c//p,B,N)
            X,Z=U
            if gcd(X*Z,N)!=1:return False
            R,S=xmul(p,U,N)
            if S%N or gcd(R,N)!=1:return False
            if p%4==1:
                b=next(j for j in range(2,p) if (j*j+1)%p==0)
                V,W=xmul(b,U,N)
                if gcd(V*Z+X*W,N)!=1:return False
            # At p=2, X a unit already excludes fixed point (0,0).
            # For p=3 mod 4, -1 has no square root mod p.
    except ValueError:return False
    return True


def check(x,h,u,projected=True):
    """Accept a single normalized x-coordinate. Failure gives no prime proof."""
    ps=orders(x,h)
    c=prod(ps)
    T=x**h
    N=T**4+1
    u%=N
    if gcd(u*(u*u-1),N)!=1:return False
    # A projected coordinate represents a point of order c*T.
    # A raw seed represents a point of order T^2.
    k=T if projected else T*T//c
    B=xmul(k,(u,1),N)
    return basis(N,c,ps,B)
