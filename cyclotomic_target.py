"""Degree-D power-of-two cyclotomic tensor. Predict the exact base-3 target."""
from math import gcd,isqrt
from collections import Counter
from gfn_audit import progression,digits
from jump_study import write
from endpoint_study import read

def target(m,s,a,k=None):
    # M=2D=2^m. x=a*2^s. N=x^D+1 is never built here.
    if m<3 or s<3 or a<1 or a%2==0 or a>=1<<s or a%3==0:
        raise ValueError("requires a positive odd a < 2^s with 3 not dividing a")
    if k is None:k=min(m,s-2)
    if not 1<=k<=min(m,s-2):raise ValueError('unsupported depth')
    M=1<<m
    D=M//2
    x=a<<s
    # The root of unity reduces to x^{-1}, not x.
    e=(pow(3,D//2,M<<k)-1)>>k
    t=(-(1+D*(x%3==1))*e)%M
    if gcd(t,M)!=1<<(m-k):raise ArithmeticError("wrong order of target")
    return t


def compare(m,s,a):
    D=1<<(m-1)
    if D*(s+a.bit_length())>16384:raise ValueError("small controls only")
    k=min(m,s-2)
    t=target(m,s,a,k)
    x=a<<s
    N=x**D+1
    y=pow(3,(N-1)>>k,N)
    hit=y==pow(x,t,N)
    proth=pow(3,(N-1)//2,N)==N-1
    if hit!=proth:raise ArithmeticError((m,s,a,k,t))
    if pow(y,1<<(k-1),N)!=(N-1 if proth else pow(3,(N-1)//2,N)):
        raise ArithmeticError("control disagreement")
    return dict(m=m,s=s,a=a,k=k,t=t,bits=N.bit_length(),prime=int(proth),low=y%(1<<64))


def controls():
    rows=[]
    for m in range(3,8):
        for s in range(4,12):
            for a in range(1,min(64,1<<s),2):
                if a%3: rows.append(compare(m,s,a))
    for m,s,a in [(7,15,73),(7,15,95),(8,17,283),(8,17,479)]:
        rows.append(compare(m,s,a))
    return rows


def factor_test(b,q,t,m=23):
    # An exact disagreement in a quotient modulo a known factor.
    D=1<<(m-1)
    if pow(b,D,q)!=q-1:raise ValueError('nonfactor')
    k=m-(t&-t).bit_length()+1
    exponent=pow(b,D,(q-1)<<k)>>k
    return pow(3,exponent,q)!=pow(b,t,q)


def lift(m,s,a):
    """Two signed powers of x for the next target, up to overall sign.
    Result (c,u,v) means c*(x**u+x**v), exponents reduced modulo 2D.
    """
    t=target(m,s,a,m)
    if s%2==0 or isqrt(a)**2!=a:raise ValueError('expected x=2*y^2')
    D=1<<(m-1)
    d=(t-1)//2
    return isqrt(a)<<(s//2),(d+D//4)%(2*D),(d-D//4)%(2*D)


def lift_value(m,s,a,modulus):
    c,u,v=lift(m,s,a)
    x=a<<s
    return c*(pow(x,u,modulus)+pow(x,v,modulus))%modulus


def lifted_controls():
    rows=[]
    for m in range(3,9):
        for s in range(m+2,18):
            if s%2==0:continue
            for root in range(1,20,2):
                a=root*root
                if a>=1<<s or a%3==0:continue
                x=a<<s
                N=x**(1<<(m-1))+1
                z=lift_value(m,s,a,N)
                y=pow(3,(N-1)>>(m+1),N)
                sign=1 if y==z else -1 if y==N-z else 0
                if z*z%N!=pow(x,target(m,s,a,m),N):raise ArithmeticError("square")
                if bool(sign)!=(pow(3,(N-1)//2,N)==N-1):raise ArithmeticError("lift")
                rows.append(dict(m=m,s=s,a=a,bits=N.bit_length(),sign=sign))
    return rows


def lifted_large():
    m=23
    qs=progression()
    rows=[]
    for s in range(25,34,2):
        for root in range(1,24,2):
            a=root*root
            x=a<<s
            if a%3==0 or not 6073352192<=x<25000000000:continue
            q=next((q for q in qs if pow(x,1<<22,q)==q-1),0)
            c,u,v=lift(m,s,a)
            if q:
                z=lift_value(m,s,a,q)
                y=pow(3,pow(x,1<<22,(q-1)<<(m+1))>>(m+1),q)
                if y in {z,-z%q}:raise ArithmeticError('factor fails to separate')
            rows.append(dict(m=m,s=s,a=a,x=x,digits=digits(x),c=c,u=u,v=v,least_factor=q))
    return rows


def large():
    rows=[]
    m=23
    for r in read("gfn_candidates"):
        a=int(r['a'])
        x=a<<17
        q=int(r['least_factor'] or 0)
        t=target(m,17,a)
        rows.append(dict(m=m,s=17,a=a,b=x,digits=int(r['digits']),k=15,t=t,
                    least_factor=q,quotient_mismatch=int(factor_test(x,q,t)) if q else -1))
    qs=progression()
    for a in range(181,256,2):
        if not a%3:continue
        x=a<<25
        q=next((q for q in qs if pow(x,1<<22,q)==q-1),0)
        t=target(m,25,a)
        rows.append(dict(m=m,s=25,a=a,b=x,digits=digits(x),k=23,t=t,
                    least_factor=q,quotient_mismatch=int(factor_test(x,q,t)) if q else -1))
    return rows


if __name__=="__main__":
    small=controls()
    print("control count",len(small),Counter(r['prime'] for r in small),flush=True)
    write('cyclotomic_small',small)
    big=large()
    for s in [17,25]:
        sub=[r for r in big if r['s']==s]
        print(s,len(sub),Counter(r['quotient_mismatch'] for r in sub),next(r for r in sub if not r['least_factor']))
    write("cyclotomic_large",big)
    lifted=lifted_controls()
    write("cyclotomic_lift",lifted)
    print("lift",len(lifted),Counter(r["sign"] for r in lifted))
    write("cyclotomic_lift_large",lifted_large())
