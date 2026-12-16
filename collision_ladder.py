"""When does bisection on the symmetric Lucas test have a useful signal?"""
from itertools import combinations
from math import gcd
from collections import Counter
from endpoint_study import read
from jump_study import write
from twin_tensor import trace
from symmetric_jump import select

def seeds(n,d):
    N=(9<<n)-1
    A=3<<((n+1)//2)
    return tuple(trace(9,9+u,N) for u in [0,2*d,-2*d,d*A,-d*A])


def ladder(n,d,steps):
    N=(9<<n)-1
    a=seeds(n,d)
    yield a
    for _ in range(steps):
        a=tuple((x*x-2)%N for x in a)
        yield a


def signals(a,N):
    diff,hit=1,1
    for u,v in combinations(a,2):
        diff=diff*(u-v)%N
    for u in a:
        hit=hit*(u-2)%N
    return gcd(N,diff),gcd(N,hit)


def first(n,check):
    lo,hi=-1,n+1
    while hi-lo>1:
        t=(hi+lo)//2
        if check(t):hi=t
        else:lo=t
    return hi if hi<=n else -1


def case(n,d):
    if d!=select(n):raise ValueError
    N=(9<<n)-1
    path=list(ladder(n,d,n))
    prime=path[n-2][0]==0
    mid=n//2
    a,b=signals(path[mid],N)
    late=signals(path[n-4],N)[0]
    f=first(n,lambda j: signals(path[j],N)[0]>1)
    h=first(n,lambda j: signals(path[j],N)[1]>1)
    if prime and (late!=N or not 0<=f<=n-4 or h!=n):
        raise ArithmeticError('missed prime')
    if not prime and h==n:raise ArithmeticError('unexpected hit')
    # Recheck actual hit locations against the endpoints of each interval.
    for i,m in enumerate([f,h]):
        if m!=-1:
            if signals(path[m],N)[i]==1 or (m>0 and signals(path[m-1],N)[i]>1):
                raise ArithmeticError('invalid boundary')
    return dict(n=n,d=d,prime=int(prime),first_pair=f,first_two=h,
                pair_mid=a,hit_mid=b,pair_deadline=late,distinct=len(set(path[n-4])))


if __name__=='__main__':
    rows=[case(int(t['n']),int(t['d'])) for t in read('jump_symmetric')]
    write('collision_ladder',rows)
    for a in rows:
        print(*(a[k] for k in ['n','prime','first_pair','first_two','distinct']),
              a['pair_mid']>1,a['hit_mid']>1)
    print(Counter((a['prime'],a['pair_mid']>1,a['hit_mid']>1) for a in rows))
