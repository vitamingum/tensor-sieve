"""Two bilinear products for differential addition and a shared torsion check."""
from math import gcd,prod
from pairing_witness import Curve,parameters,symbol
from split_orders import orders


def double(P,N,plus):
    X,Z=P
    if plus:
        A=(X+Z)**2%N
        B=(X-Z)**2%N
        return (2*A*B%N,(A+B)*(A-B)%N)
    A=(X+Z)*(X-Z)%N
    B=2*X*Z%N
    L=(A+B)**2%N
    R=(A-B)**2%N
    return (L+R,L-R)


def ladder(k,D,N,plus=False):
    """Return normalized coordinates of [k]S and [k+1]S as (X:Z) pairs.
    Sign is for f(X) = X^3 +/- X. Requires D finite and nonzero in each field.
    """
    a,b=D
    if k<1 or gcd(a*b,N)!=1:raise ValueError('bad difference')
    X,Z=D
    U,V=double(D,N,plus)
    for bit in bin(k)[3:]:
        if bit=='1':X,Z,U,V=U,V,X,Z
        if plus:
            # Split multiplication tensor. Four independent products per layer.
            L=X+Z
            R=X-Z
            A=L*L%N
            B=R*R%N
            C=L*(U-V)%N
            E=R*(U+V)%N
            X,Z=2*A*B%N,(A+B)*(A-B)%N
        else:
            # Three products for complex multiplication. Four for doubling.
            A=(X+Z)*(X-Z)%N
            B=2*X*Z%N
            J=X*U%N
            K=Z*V%N
            C=J+K
            E=(X-Z)*(U+V)%N-J+K
            A,B=(A+B)**2%N,(A-B)**2%N
            X,Z=A+B,A-B
        if plus:C,E=C+E,C-E
        U,V=b*(C*C%N)%N,a*(E*E%N)%N
        if bit=='1':X,Z,U,V=U,V,X,Z
    return (X,Z),(U,V)


def affine_pair(P,Q,N):
    X,Z=P
    U,V=Q
    inv=pow(Z*V,-1,N)
    return (X*V%N*inv%N,U*Z%N*inv%N)


def project(a,k,N,plus=False):
    """Recover the ordinate using the known difference S. No square root."""
    sign=1 if plus else -1
    d=a**3+sign*a
    if gcd(2*d,N)!=1:raise ValueError("bad seed")
    v,w=affine_pair(*ladder(k,(a,1),N,plus),N)
    f=v*(v*v%N+sign)%N
    X=d*v%N
    Y=d*(f+d-(v-a)**2%N*(w+v+a))%N
    if Y&1:Y+=N
    Y//=2
    if (Y*Y-X*(X*X+sign*d*d))%N:raise ArithmeticError('invalid ordinate')
    return (X,Y,1)


def generate(x,h,a,plus=False):
    ps,N,m,F=parameters(x,h)
    d=a**3+(a if plus else -a)
    E=Curve(N,d,m)
    if plus:E.A=d*d
    P=project(a,m//F,N,plus)
    W=E.pair(P,F)
    return P[:2],W,{p:pow(W,F//p**e,N) for p,e in ps.items()}


def parts(B,ps,N,plus):
    """Yield [c/p]B by sharing multiplications through a product tree."""
    if len(ps)==1:
        yield ps[0],B
        return
    # Balance by bit length, deterministic even for unequal factors.
    left=[];right=[];l=r=1
    for p in sorted(ps,reverse=True):
        if l<=r:left.append(p);l*=p
        else:right.append(p);r*=p
    yield from parts(ladder(r,B,N,plus)[0],left,N,plus)
    yield from parts(ladder(l,B,N,plus)[0],right,N,plus)


def tree_check(B,ps,N,plus):
    # All workers share [p]([c/p]B) = [c]B. Test it once at p=2.
    for p,U in parts(B,tuple(ps),N,plus):
        X,Z=U
        if gcd(X*Z,N)!=1:return False
        if p==2:
            # The two finite, nonfixed 2-torsion points have u^2 = -sign.
            if (X*X+(1 if plus else -1)*Z*Z)%N:return False
        elif p%4==1:
            b=next(v for v in range(2,p) if (v*v+1)%p==0)
            j,k=ladder(b,U,N,plus)[0]
            if gcd(j*Z+k*X,N)!=1:return False
    return True


def check(x,h,u,projected=False,plus=False):
    ps=orders(x,h)
    T=x**h
    N=T**4+1
    u%=N
    if gcd(u*(u*u+(1 if plus else -1)),N)!=1:return False
    k=T if projected else T*T//prod(ps)
    try:
        B=ladder(k,(u,1),N,plus)[0]
        return tree_check(B,ps,N,plus)
    except ValueError:return False


def plus_seeds(x,h,limit=2048):
    for a in range(2,limit+1):
        if symbol(a,x,h)==-1 and symbol(a**3+a,x,h)==1:yield a
