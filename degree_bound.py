"""Exact checks of the degree obstruction for uniform polynomial witness maps."""
import csv
from itertools import product
from math import prod
import sys
from double import depth, iterate
from score import lucas_lehmer


def roots(n,t):
    """Enumerate trace roots for small known primes, for validation only."""
    if not lucas_lehmer(n) or not 0<=t<=min(n-2,18):
        raise ValueError('small known-prime fixtures only')
    N=(1<<n)-1
    A=[0]
    for _ in range(t):
        A=[z for x in A for w in [pow(2+x,(N+1)//4,N)] for z in (w,N-w)]
    if len(set(A))!=1<<t or any(iterate(a,t,N)!=0 for a in A):
        raise ArithmeticError('trace roots')
    return A


def interpolate_check(n,t,s):
    """Enumerate all maps of degree <=2^(t-s) via interpolation on D+1 points.
    The number of target assignments is 2^(s*(D+1)), independent of field size.
    """
    p=(1<<n)-1
    D=1<<(t-s)
    if s<1 or not s<t or s*(D+1)>18:
        raise ValueError('exhaustive fixture too big')
    X=roots(n,t)
    Y=set(roots(n,s))
    first=X[:D+1]
    weights=[]
    for x in X[D+1:]:
        weights.append([prod((x-b)*pow(a-b,-1,p)%p for b in first if b!=a)%p
                        for a in first])
    solutions=[]
    for values in product(Y,repeat=D+1):
        if len(set(values))==1:
            continue
        if all(sum(v*w for v,w in zip(values,row))%p in Y for row in weights):
            solutions.append(values)
    predicted={tuple(sign*iterate(x,t-s,p)%p for x in first) for sign in (-1,1)}
    if len(solutions)!=2 or set(solutions)!=predicted:
        raise ArithmeticError('unexpected equality case')
    return len(Y)**(D+1),len(solutions)


def experiment():
    for n,t,s in [(13,3,2),(13,4,2),(13,5,2),(17,5,3),(19,5,3),(31,7,6)]:
        tried,passed=interpolate_check(n,t,s)
        yield n,t,s,1<<(t-s),tried,passed


def multiseed(n,t,k):
    """Test the degree-two endpoint on k input axes using quadratic interpolation."""
    if not 2<=t<=4 or k not in (2,3) or (t-1)*(k+2)*(k+1)//2>16:
        raise ValueError('small fixtures only')
    X=roots(n,t)
    Y=set(roots(n,t-1))
    p=(1<<n)-1
    # Values at origin, two offsets on each axis, one on each pair.
    a,b,c=X[:3]
    samples=[point for point in product((a,b,c),repeat=k)
             if sum((a,b,c).index(q) for q in point)<=2]
    where={point:i for i,point in enumerate(samples)}
    rows=[]
    for point in product(X,repeat=k):
        if point in where:
            continue
        # Decompose a quadratic into the value at the origin, one-variable
        # differences on each axis, then bilinear mixed differences.
        r=[0]*len(samples)
        origin=(a,)*k
        r[where[origin]]=1
        for j in range(k):
            r[where[origin]]-=1
            for x in (a,b,c):
                idx=where[origin[:j]+(x,)+origin[j+1:]]
                r[idx]+=prod((point[j]-y)*pow(x-y,-1,p)%p for y in (a,b,c) if x!=y)
            for l in range(j):
                scale=(point[j]-a)*(point[l]-a)*pow((b-a)**2,-1,p)%p
                for i1,i2 in product((0,1),repeat=2):
                    z=list(origin)
                    z[l],z[j]=(a,b)[i1],(a,b)[i2]
                    r[where[tuple(z)]]+=scale if i1==i2 else -scale
        rows.append([v%p for v in r])
    solutions={values for values in product(Y,repeat=len(samples)) if len(set(values))>1 and
               all(sum(v*w for v,w in zip(values,row))%p in Y for row in rows)}
    predicted={tuple(sign*(x[j]**2-2)%p for x in samples)
               for j in range(k) for sign in (-1,1)}
    if solutions!=predicted:
        raise ArithmeticError('unexpected multiseed solution')
    return len(Y)**len(samples),len(solutions)


def actual():
    for n in (13,17,19):
        p=(1<<n)-1
        t=n-2
        s=depth(n)
        Y=set(roots(n,s))
        X=roots(n,t)
        hits=[sum(iterate(x,t-s-save,p) in Y for x in X) for save in (0,1)]
        if hits!=[len(X),0]:
            raise ArithmeticError('unexpected endpoint')
        print(f'n={n}: {len(X)} maximal traces, {len(Y)} targets, '
              f'{hits[0]} hits at full depth, {hits[1]} after truncating one step',
              file=sys.stderr)


if __name__=='__main__':
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['n','source_depth','target_depth','degree_cap','interpolants','universal_nonconstant'])
    out.writerows(experiment())
    for t,k in [(2,2),(3,2),(2,3)]:
        print('multiseed',t,k,multiseed(13,t,k),file=sys.stderr)
    actual()
