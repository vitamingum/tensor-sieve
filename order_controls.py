"""Negative controls and exhaustive small-state check for the order experiment."""
import csv
from fractions import Fraction
from math import gcd
from pathlib import Path
from guarded_order import (Group,Plan,indices,compact,verify_compact,verify_raw)

# (h, b, d). 1 + (b 2^h)^3 = (1+c)(1-c+c^2) where c=b 2^h.
# Small bases 3 and d give high-order components on the two factors.
CONTROLS=[(146,3763,5),(290,42757,5),(434,9835,11)]


def hard_case(h,b,d):
    c=b<<h
    u,v=c+1,c*c-c+1
    g=Group(3*h,b**3)
    plan=Plan((h-2)//144)
    s=plan.guard
    x=pow(3,(u-1)>>(s+1),u)
    y=pow(d,(v-1)>>(s+1),v)
    a=(x+u*((y-x)*pow(u,-1,v)%v),)
    if u*v!=g.N or gcd(u,v)!=1 or not g.member(a) or g.squares(a,s)!=g.minus:
        raise ArithmeticError('bad negative control')
    # Attach correct prefix checkpoints to a false terminal point.
    t=plan.prefix(g.n)
    tree=(a,)+tuple(g.squares(g.base,j) for j in indices(0,t,plan.rounds))
    if g.squares(g.base,t)==a:
        raise ArithmeticError('unexpected endpoint')
    return g,plan,tree


def max_success(D,rounds,bits,t,initial):
    """Exact adaptive maximum on the cyclic group of order 2^D.
    Track the exponent of 2 in the order of the error. All errors of a
    given order are equivalent by multiplication of the log by an odd unit.
    Enumerate every possible midpoint error and every verifier challenge.
    """
    if not 1<=D<=12 or not 1<=bits<=5 or t<1<<rounds or not 0<=initial<=D:
        raise ValueError('tiny groups only')
    Q=1<<D
    def level(z):
        z%=Q
        return 0 if not z else D-(z&-z).bit_length()+1
    # Number of accepting suffix challenge strings. State zero is the identity.
    win=[1]+[0]*D
    for i in reversed(range(rounds)):
        e=pow(2,t>>(i+1),Q)
        new=[]
        for j in range(D+1):
            delta=0 if j==0 else 1<<(D-j)
            new.append(max(sum(win[level(delta+(c-e)*u)] for c in range(1<<bits))
                           for u in range(Q)))
        win=new
    return Fraction(win[initial],1<<(bits*rounds))


def rows():
    for b,r,t in ((1,1,3),(1,2,7),(2,1,3),(2,2,5),(2,3,11),(3,2,9),(4,2,10)):
        D=r*b+1
        guarded=max_success(D,r,b,t,D)
        naked=max_success(D,r,b,t,1)
        yield (D,r,b,t,str(naked),str(guarded),str(Fraction(r,1<<b)))


def controls():
    for h,b,d in CONTROLS:
        g,p,tree=hard_case(h,b,d)
        direct=g.direct()
        proof=compact(g,p,tree)
        checks=(verify_raw(g,p,tree),verify_compact(g,p,proof))
        if direct or any(checks):
            raise ArithmeticError((h,b,d))
        yield (g.n,g.k,h,b,d,p.guard,1,int(direct),*map(int,checks))


if __name__=='__main__':
    from sys import argv
    folder=Path(argv[1]) if len(argv)>1 else Path('build')
    folder.mkdir(exist_ok=True,parents=True)
    for name,header,fn in [('order_false','n k h b d guard tail_ok direct raw compact',controls),
                           ('order_toy','D rounds bits length unguarded_max guarded_max bound',rows)]:
        with (folder/(name+'.csv')).open('w') as f:
            w=csv.writer(f,lineterminator='\n')
            w.writerow(header.split())
            for row in fn():
                print(*row)
                w.writerow(row)
