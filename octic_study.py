"""An octic prediction, a scheduled pair and two single-trace criteria.
No predicted value is treated as a test result for an unknown number.
"""
from functools import lru_cache
from math import gcd,isqrt
from collections import Counter
from statistics import median
from jump_study import write,RECORD
from endpoint_study import read
from proth_batch import primes
from study_twin import jacobi
from twin_tensor import trace,iterate


@lru_cache(None)
def gaussians(limit=4096):
    out=[]
    for q in primes(limit):
        if q%8!=1:continue
        a,b=next((a,isqrt(q-a*a)) for a in range(1,isqrt(q)+1)
                 if isqrt(q-a*a)**2==q-a*a)
        i=(-a*pow(b,-1,q))%q
        t=next(x for x in range(1,q) if x*x%q==i)
        out.append((q,a,b,t))
    return tuple(out)


def symbol(n,c,q,a,b,t):
    """Return index and both factors of (1-h sqrt(2) / (a+bi))_8.
    Assumes the certified enumeration supplied q, a, b, t.
    """
    if n<13 or n%2!=1 or c<=0 or c%2!=1:raise ValueError('odd exponent and coefficient')
    if q!=a*a+b*b or q%8!=1 or (a+b*t*t)%q:raise ValueError('wrong root')
    h=c*pow(2,(n-1)//2,q)%q
    if (2*h*h-1)%q==0:return None
    terms=[]
    for u in (t,q-t):
        rt=(u+pow(u,-1,q))%q
        val=(1-h*rt)%q
        power=pow(val,(q-1)//8,q)
        idx=next(j for j in range(8) if pow(u,j,q)==power)
        terms.append((u,rt,val,power,idx))
    return sum(z[-1] for z in terms)%8,terms


def pick(n,c=3):
    left=right=None
    for data in gaussians():
        s=symbol(n,c,*data)
        if s is None:continue
        if left is None and s[0]%2:left=data
        if right is None and s[0]==4:right=data
        if left and right:return left,right
    raise ValueError('no useful auxiliary pair in range')


def mul(x,y,N):
    a,b=x
    c,d=y
    return ((a*c-b*d)%N,(a*d+b*c)%N)


def power(x,j,N):
    z=(1,0)
    while j:
        if j%2:z=mul(x,z,N)
        x=mul(x,x,N)
        j//=2
    return z


def point(data,c,N):
    q,a,b,_=data
    inv=pow(q,-1,N)
    return power(((a*a-b*b)*inv%N,2*a*b*inv%N),c*c,N)


def simple_seed(data,c,N):
    q,a,b,_=data
    return trace(c*c,(2*(a*a-b*b)*pow(q,-1,N))%N,N)


def schedule(n,c,r):
    if not 1<=r<=n-3:raise ValueError('rung')
    N=(c*c<<n)-1
    alpha,beta=pick(n,c)
    g,h=point(alpha,c,N),point(beta,c,N)
    advance=n-2-r
    for _ in range(advance-1):
        h=mul(h,h,N)
    # Real parts of g*h and g*conj(h) share both scalar products.
    x,y=2*g[0]*h[0],2*g[1]*h[1]
    return (x-y)%N,(x+y)%N,advance-1


def reference(n,c):
    # An independent conventional Lucas criterion. A prime must supply a usable
    # parameter if one with the two required symbols is found. A nontrivial
    # gcd settles a composite without using any octic information.
    N=(c*c<<n)-1
    if not (1<=c and c%2 and (1<<n)-1>isqrt(N)):raise ValueError
    for u in range(3,4096):
        g=gcd(u*u-4,N)
        if 1<g<N:return False
        if jacobi(u-2,N)==1 and jacobi(u+2,N)==-1:
            return iterate(trace(c*c,u,N),n-2,N)==0
    raise ArithmeticError('no reference parameter')


def run_pair(n,c,r,prime):
    N=(c*c<<n)-1
    a,b=pick(n,c)
    x,y,work=schedule(n,c,r)
    first=-1
    for j in range(r+1):
        if first<0 and x==y:first=j
        if j==r-1:
            unit=gcd(x-y,N)==1
            opposite=(x+y)%N==0
        if j<r:x,y=(x*x-2)%N,(y*y-2)%N
    enough=N<((1<<r)-1)**2
    if prime and not (unit and opposite and first==r):raise ArithmeticError('collision missed')
    if enough and (unit and opposite)!=prime:raise ArithmeticError('incorrect certificate')
    return dict(n=n,c=c,prime=int(prime),qa=a[0],qb=b[0],target=r,setup_squares=work,
                first=first,opposite=int(opposite),unit=int(unit),size_bound=int(enough))


def norm_three(n):
    if n%2!=1 or n<17:raise ValueError
    N=(9<<n)-1
    w=-3266*pow(19683,-1,N)%N
    gate=(n+5)//2
    y=iterate(w,gate,N)
    if y==2:
        return 'fallback',reference(n,3)
    u=iterate(y,n-6-gate,N)
    A=3<<((n+1)//2)
    return 'short',u in {0,2,N-2,A,N-A}


def campaign():
    rows=[]; evidence=[]; short=[]
    for n in range(19,72,2):
        for c in range(1,32,2):
            prime=reference(n,c)
            N=(c*c<<n)-1
            a,b=pick(n,c)
            # The input is available before the scheduled two-trace suffix.
            r=(N.bit_length()+1)//2+1
            assert N<((1<<r)-1)**2 and N<((1<<(n-2))-1)**2
            rows.append(run_pair(n,c,r,prime))
            A=c<<((n+1)//2)
            u=iterate(simple_seed(b,c,N),n-5,N)
            if (u in (A,N-A))!=prime:raise ArithmeticError("one-seed test")
            if prime:
                for data in gaussians()[:20]:
                    q=data[0]
                    idx,_=symbol(n,c,*data)
                    z=point(data,c,N)
                    target=power(z,1<<(n-3),N)
                    # zeta=(1+i)/sqrt(2) at the selected prime.
                    h=c<<((n-1)//2)
                    if target!=power((h,h),(-idx)%8,N):
                        raise ArithmeticError("octic orientation")
                    evidence.append(dict(n=n,c=c,q=q,index=idx,real=target[0],imag=target[1]))
    for n in range(17,518,2):
        prime=reference(n,3)
        mode,answer=norm_three(n)
        if prime!=answer:raise ArithmeticError("norm three test")
        short.append(dict(n=n,prime=int(prime),mode=mode))
    write('octic_pairs',rows)
    write('octic_orientation',evidence)
    write('octic_three',short)
    print('pair controls',len(rows),Counter(r['prime'] for r in rows),len(evidence))
    print('norm 3',Counter((a['mode'],a['prime']) for a in short))


def record():
    rows=[]
    for role,data in zip(['anchor','probe'],pick(RECORD)):
        q,a,b,t=data
        idx,terms=symbol(RECORD,3,*data)
        for u,rt,val,power8,s in terms:
            rows.append(dict(role=role,a=a,b=b,q=q,t=u,sqrt2=rt,pi=val,power=power8,
                             component=s,index=idx))
    write('octic_record',rows)
    print(rows)
    # Explicit rational pair at r=n-5. Denominators are units at N.
    from fractions import Fraction
    def exact(a,b):
        def product(z,w):
            x,y=z; t,u=w
            return x*t-y*u,x*u+y*t
        z=(1,0)
        for _ in range(18):z=product(z,(a,b))
        return tuple(Fraction(v,(a*a+b*b)**9) for v in z)
    g=exact(1,4)
    v,w=exact(5,16)
    for _ in range(2):v,w=v*v-w*w,2*v*w
    pair=[]
    for tag,t in [('plus',2*(g[0]*v-g[1]*w)),('minus',2*(g[0]*v+g[1]*w))]:
        pair.append(dict(rung=RECORD-5,branch=tag,numerator=t.numerator,denominator=t.denominator))
    write('octic_rationals',pair)


if __name__=='__main__':
    record()
    campaign()
    runs=read('octic_ladder')
    for m in range(3):
        print('128-step horizon',m,median(int(x['total_ns']) for x in runs
          if int(x['method'])==m and int(x['n'])==RECORD)/1e9)
