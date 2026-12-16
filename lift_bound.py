"""Minimum coefficient energy for known small residues, including the next root."""
from endpoint_study import read
from jump_study import write
from cyclotomic_target import lift_value


def minimum(x,D,value):
    """Minimize sum(p_j^2) for P(x) == value (mod x^D+1), deg P < D.
    A minimizer has |p_j| <= x/2. See RECIPROCITY.md.
    """
    if x<4 or x%2 or D<2:raise ValueError
    N=x**D+1
    r=value%N
    states={r:0,r-N:0}
    for _ in range(D):
        nxt={}
        for n,cost in states.items():
            q,d=divmod(n,x)
            for b,rest in ((d,q),(d-x,q+1)):
                if abs(b)>x//2:continue
                e=cost+b*b
                if rest not in nxt or e<nxt[rest]:nxt[rest]=e
        states=nxt
    return states[0]


def profiles():
    rows=[]
    for r in read('cyclotomic_lift'):
        if r['sign']=='0':continue
        m,s,a,sign=(int(r[k]) for k in ('m','s','a','sign'))
        D=1<<(m-1)
        x=a<<s
        N=x**D+1
        z=lift_value(m,s,a,N)
        y=pow(3,a**D,N)
        for k in range(s*D,m-1,-1):
            e=minimum(x,D,y)
            if k==m and e!=1:raise ArithmeticError('monomial')
            if k==m+1 and (y!=sign*z%N or e!=x):raise ArithmeticError('first lift')
            if k==m+2 and e<=x:raise ArithmeticError('second lift')
            rows.append(dict(m=m,s=s,a=a,k=k,x=x,energy=e))
            y=y*y%N
    return rows


if __name__=='__main__':
    rows=profiles()
    write('lift_energy',rows)
    print(len(rows),'entries')
    for r in rows:
        if r['k']==r['m']+2:print(r)
