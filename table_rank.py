"""Check a lower bound on the rank required to certify all row differences
at once. Small examples only. Every scalar inverse is found by enumeration.
"""
import csv
from itertools import combinations,product
from math import isqrt
from pathlib import Path


def words(positions,base,alphabet):
    return [sum(t*base**j for t,j in zip(digits,positions))
            for digits in product(range(alphabet),repeat=len(positions))]


def independent(matrix,n):
    """Division-free independence check. The rank claim is only over a field."""
    a=[row[:] for row in matrix]
    for i in range(len(a)):
        j=next((k for k in range(i,len(a)) if a[k][i]%n),None)
        if j is None:return False
        a[i],a[j]=a[j],a[i]
        for j in range(i+1,len(a)):
            u,v=a[i][i],a[j][i]
            a[j]=[(u*b-v*c)%n for b,c in zip(a[j],a[i])]
    return True


def audit(base,exponent,sign):
    if sign not in (-1,1) or base<2 or exponent<2 or (sign<0 and base!=2):
        raise ValueError('family')
    n=base**exponent+sign
    if n>10000:raise ValueError('small examples only')
    h=exponent if sign==1 else (exponent+1)//2
    m=isqrt(base-1)+1 if sign==1 else 2
    positions=tuple(range(h))
    vals=words(positions,base,m)
    inverses={}
    stats=dict(base=base,exponent=exponent,sign=sign,n=n,words=len(vals),
               impossible_difference=None,cuts=0,biggest_minor=0)
    for u in vals:
        for v in vals:
            if u==v:continue
            d=(u-v)%n
            if d not in inverses:
                w=next((k for k in range(1,n) if k*d%n==1),None)
                if w is None:
                    stats['impossible_difference']=abs(u-v)
                    return stats
                inverses[d]=w
    for k in range(1,h//2+1):
        for left in combinations(positions,k):
            if 2*k==h and 0 not in left:continue
            right=tuple(j for j in positions if j not in left)
            xs=words(left,base,m)
            ys=words(right,base,m)[1:len(xs)]
            ys.append(-base**right[0])
            if len(ys)!=len(xs):raise AssertionError('minor size')
            minor=[[inverses[(x+y)%n] for y in ys] for x in xs]
            if not independent(minor,n):raise AssertionError('rank loss')
            stats['cuts']+=1
            stats['biggest_minor']=len(xs)
    return stats


if __name__=='__main__':
    results=[audit(*case) for case in [(2,4,1),(4,4,1),(6,4,1),(8,4,1),(2,8,1),
                                       (2,7,-1),(2,11,-1),(2,13,-1)]]
    folder=Path('results')
    folder.mkdir(exist_ok=True)
    with (folder/'shadow_rank.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=results[0])
        w.writeheader()
        w.writerows(results)
