"""Generate split-order witnesses via elliptic-curve torsion and a Weil pairing.

Candidate status only comes from the independent order verifier. A failed seed
is not a compositeness proof. This Python implementation targets small inputs.
"""
from math import gcd,prod
from split_orders import orders,verify
from study_twin import jacobi

def symbol(a,x,h):
    """Jacobi(a, x^(4h)+1) using a small modulus, for positive a, even x."""
    if a<=0 or x<2 or x%2 or h<1:raise ValueError('symbol parameters')
    u=a//(a&-a)
    return jacobi(1+pow(x,4*h,u),u)


def seeds(x,h,limit=2048,two=True):
    for a in range(2,limit+1):
        if two and symbol(a,x,h)!=-1:continue
        if symbol(a**3-a,x,h)==1:yield a


def point(a):
    d=a**3-a
    return d,(a*d,d*d,1)


class Curve:
    """Y^2 = X^3 - d^2 X. Jacobian triples denote (X/Z^2, Y/Z^3)."""
    def __init__(self,N,d,i):
        if N<=2 or gcd(2*d,N)!=1 or (i*i+1)%N:raise ValueError('curve parameters')
        self.N,self.d,self.i=N,d,i
        self.A=-(d*d)

    def affine(self,P):
        if P is None:return None
        X,Y,Z=P
        N=self.N
        u=pow(Z,-1,N)
        xx=X*u*u%N
        yy=Y*u*u*u%N
        if (yy*yy-xx*(xx*xx+self.A))%N:raise ArithmeticError('off curve')
        return (xx,yy)

    def step(self,P,Q,need_line=False):
        """Add points, optionally returning the secant or tangent.
        A vertical line has identical values at R and -R, so its ratio is 1.
        """
        if P is None:return Q,None
        if Q is None:return P,None
        N=self.N
        X,Y,Z=P
        a,b,c=Q
        zz=Z*Z%N
        line=None
        if P!=Q:
            cc=c*c%N
            U=X*cc%N
            V=Y*cc%N*c%N
            H=(a*zz-U)%N
            R=(b*zz%N*Z-V)%N
            if H:
                hh=H*H%N
                hhh=hh*H%N
                t=U*hh%N
                x=(R*R-hhh-2*t)%N
                y=(R*(t-x)-V*hhh)%N
                z=H*Z%N*c%N
                if need_line:line=(-R*zz%N,z*zz%N,(R*X-H*c%N*Y)%N)
                return (x,y,z),line
            if R:return None,None
        if Y%N==0:return None,None
        yy=Y*Y%N
        S=4*X*yy%N
        M=(3*X*X+self.A*(zz*zz%N))%N
        x=(M*M-2*S)%N
        y=(M*(S-x)-8*yy*yy)%N
        z=2*Y*Z%N
        if need_line:line=(-M*zz%N,z*zz%N,(M*X-2*yy)%N)
        return (x,y,z),line

    def mul(self,k,P):
        if k<0:raise ValueError('nonnegative scalar')
        R=None
        for bit in bin(k)[2:]:
            R=self.step(R,R)[0]
            if bit=='1':R=self.step(R,P)[0]
        return R

    def pair(self,P,n):
        """Normalized Weil e_n(P,iP) with one Miller loop and a sign correction."""
        if P is None or n<2:raise ValueError('point or order')
        N=self.N
        x,y=self.affine(P)
        P=(x,y,1)
        # Q=iP. Vertical lines and the individual line normalizations cancel.
        qx,qy=-x,self.i*y%N
        R=P
        num=den=1
        for bit in bin(n)[3:]:
            num=num*num%N
            den=den*den%N
            for double in ([True,False] if bit=='1' else [True]):
                R,line=self.step(R,R if double else P,True)
                if line is not None:
                    U,V,W=line
                    a=(U*qx+W)%N
                    b=V*qy%N
                    num=num*(a+b)%N
                    den=den*(a-b)%N
        if R is not None:raise ValueError('not torsion')
        return pow(-self.i,n%4,N)*num*pow(den,-1,N)%N


def parameters(x,h):
    shape=orders(x,h)
    if x.bit_length()*4*h>32768:raise ValueError('small control only')
    m=x**(2*h)
    F=prod(p**e for p,e in shape.items())
    return shape,m*m+1,m,F


def generate(x,h,a):
    """One public point, one projection, one pairing, one output per worker."""
    shape,N,m,F=parameters(x,h)
    d,S=point(a)
    E=Curve(N,d,m)
    P=E.mul(m//F,S)
    if P is None:raise ValueError('zero point')
    w=E.pair(P,F)
    parts={p:pow(w,F//(p**e),N) for p,e in shape.items()}
    return E.affine(P),w,parts


def worker(x,h,a,p=3):
    """Generate just one of the original scalar witnesses."""
    shape,N,m,F=parameters(x,h)
    r=p**shape[p]
    d,S=point(a)
    E=Curve(N,d,m)
    return E.pair(E.mul(m//r,S),r)


def find(x,h,limit=2048):
    for attempt,a in enumerate(seeds(x,h,limit),1):
        try:coord,W,ws=generate(x,h,a)
        except (ValueError,ArithmeticError):continue
        if verify(x,h,ws):return attempt,a,coord,W,ws
    return None
