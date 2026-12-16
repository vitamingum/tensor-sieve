"""Local arithmetic tensor spectra on the integral trace tower.

Small fixtures use exact multiplication matrices and q-local elimination.
Factor data are for calibration, never a factor-free oracle.
"""
from fractions import Fraction
from double import iterate


def square_sub_two(a):
    b = [0]*(2*len(a)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(a):
            b[i+j] += u*v
    b[0] -= 2
    return b


def tower(j):
    if not 1 <= j <= 6:
        raise ValueError("matrix fixtures are small")
    polys = [[0,1]]
    for _ in range(j):
        polys.append(square_sub_two(polys[-1]))
    return polys


def mul(a,b,f):
    n=len(f)-1
    buf=[0]*max(n,len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            buf[i+j]+=x*y
    for i in range(len(buf)-1,n-1,-1):
        u=buf[i]
        for j,v in enumerate(f[:-1]):
            buf[i-n+j]-=u*v
    return buf[:n]


def matrix(f,g):
    cols=[g+[0]*(len(f)-1-len(g))]
    for _ in range(len(f)-2):
        cols.append(mul(cols[-1],[0,1],f))
    return [list(r) for r in zip(*cols)]


def valuations(mat,q):
    """Smith exponents over Z_(q), pivoting on minimum valuation. Exact fractions."""
    a=[[Fraction(x) for x in row] for row in mat]
    def val(x):
        n=abs(x.numerator)
        if x.denominator%q==0 or not n:
            raise ArithmeticError('nonintegral or zero pivot')
        v=0
        while n%q==0:
            v+=1
            n//=q
        return v
    out=[]
    while a:
        v,i,j=min((val(x),i,j) for i,row in enumerate(a) for j,x in enumerate(row) if x)
        out.append(v)
        a[0],a[i]=a[i],a[0]
        for row in a:
            row[0],row[j]=row[j],row[0]
        first=a[0]
        tail=[]
        for row in a[1:]:
            u=row[0]/first[0]
            tail.append([x-u*y for x,y in zip(row[1:],first[1:])])
        a=tail
    return out


def splits(p,j):
    polys=tower(j)
    b=1<<((p-1)//2)
    for sign in (1,-1):
        h=[-sign*b*x for x in polys[j-1]]
        h[0]+=1
        yield polys[-1],h


def prefix(j,a,r):
    if not 1<=r<=j:
        raise ValueError('bad prefix length')
    polys=tower(j)
    u=[1]
    for i in range(r):
        term=polys[i][:]
        term[0]+=a
        u=mul(u,term,polys[j])
        a=a*a-2
    return u


def phi(f,g,q):
    return sum(Fraction(1,q**v) for v in valuations(matrix(f,g),q))


def measure(p,j,a,r,q):
    """Direct evaluation using four integral output maps and no trace-orbit formula."""
    u=prefix(j,a,r)
    d=[]
    for f,h in splits(p,j):
        d.append(phi(f,h,q)-phi(f,mul(h,u,f),q))
    return tuple(d)


def predicted(p,j,a,r,q):
    """Independent scalar prediction. Return the local drops for h_plus and h_minus."""
    if not 1<=r<j or pow(2,p,q)!=1:
        raise ValueError('bad test parameters')
    Q=q
    while pow(2,p,Q*q)==1:
        Q*=q
    x=iterate(a,j-1,q)
    if (x*x-2)%q:
        return (Fraction(0),Fraction(0))
    qv=q
    while iterate(a,j,qv*q)==0:
        qv*=q
    delta=(2**r-1)*Fraction(qv-1,qv)
    return tuple(delta/Q if (s*pow(2,(p-1)//2,q)*x-1)%q==0 else delta
                 for s in (1,-1))


def contrast(d):
    return (d[1]-d[0])/sum(d) if sum(d) else None


def fixtures():
    # CRT positive control. Pick roots on opposite sides for the two known factors.
    q1,q2=47,178481
    mixed=3+q1*(((20688-3)*pow(q1,-1,q2))%q2)
    for p,j,a,q in [(23,2,3,q1),(23,2,3,q2),(23,2,mixed,q1),(23,2,mixed,q2),
                    (5,3,4,31),(7,5,4,127),(13,4,4,8191),(13,4,66,8191)]:
        for r in range(1,j):
            d=measure(p,j,a,r,q)
            if d!=predicted(p,j,a,r,q):
                raise ArithmeticError((p,j,a,r,q,d))
            yield (p,j,a,r,q,*d,contrast(d))


if __name__=='__main__':
    import sys
    import csv
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow(['p','j','a','r','q','D_plus','D_minus','contrast'])
    w.writerows(fixtures())
