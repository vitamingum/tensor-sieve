"""Bisection of divisibility along a Lucas trajectory, with a sequential cost counter."""
import csv
from math import gcd
from pathlib import Path
from statistics import median
from endpoint_study import read,gate
from prime_rungs import path
from proth_batch import primes
from quarter_proth import bound
from twin_tensor import iterate,trace

RECORD = 136279843
OUT = Path(__file__).resolve().parent / "results"
SMALL = tuple(primes(10_000))


def first_true(n, check):
    """Return n+1 for no hit in [0,n]. The sentinel is never probed."""
    a,b = -1,n+1
    while b-a>1:
        m=(a+b)//2
        if check(m):
            b=m
        else:
            a=m
    return b


def bisect_factor(n,w,N):
    # Reuse the nearest already generated state below each midpoint.
    cache={0:w}
    calls=work=0
    def probe(i):
        nonlocal calls,work
        j=max(k for k in cache if k<=i)
        cache[i]=iterate(cache[j],i-j,N)
        work+=i-j
        calls+=1
        return gcd(cache[i]-2,N)>1
    idx=first_true(n,probe)
    g=gcd(cache[idx]-2,N) if idx<=n else 1
    return idx,g,calls,work


def experiment(r,k):
    n=r+2
    N,seq,end=path(r,k)
    seq.extend((end,iterate(end,1,N),iterate(end,2,N)))
    G=[gcd(x-2,N) for x in seq]
    if any(v%u for u,v in zip(G,G[1:])):
        raise ArithmeticError("lost divisibility")
    hit,factor,calls,work=bisect_factor(n,trace(k,9,N),N)
    if hit!=next((i for i,g in enumerate(G) if g!=1),n+1):
        raise ArithmeticError("wrong bisection")
    if (hit==n)!=(end==0):
        raise ArithmeticError("wrong endpoint")
    small=next((q for q in SMALL if N%q==0),0)
    return dict(r=r,k=k,prime=int(not end),first=hit if hit<=n else -1,
                factor=factor,probes=calls,steps=work,at6=G[6],mid=G[n//2],
                final=G[n],small=small,early_failure=int(any(
                    not gate(x,n,k)[2] for x in seq[:r-1])))


def main():
    rows=[experiment(int(t['r']),int(t['k'])) for t in read('cut_rungs')]
    with (OUT/'rung_bisection.csv').open('w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)
    print("early factors by rung", [sum(t['first']==j for t in rows) for j in range(7)])
    print("first hits outside small sieve",sum(0<=t['first']<t['r']+2 and not t['small'] for t in rows))
    print("sieved composites",sum(bool(t['small']) for t in rows))
    for title,subset in [('prime',[t for t in rows if t['prime']]),
                         ('early',[t for t in rows if 0<=t['first']<t['r']+2]),
                         ('miss',[t for t in rows if t['first']==-1])]:
        print(title,len(subset),"probes",sum(t['probes'] for t in subset),
              "bisection steps",sum(t['steps'] for t in subset),
              "regular steps",sum(t['r'] for t in subset))
    print(bound(RECORD,4))
    for hit in [RECORD,RECORD+1]:
        requests=[]
        first_true(RECORD,lambda i: requests.append(i) or i>=hit)
        print(hit,len(requests),requests[0],requests[-1])
    dense=[a for a in read('rung_window') if int(a['n'])==RECORD and a['kind']=='dense']
    print("window and full median ns",*[median(int(a[col]) for a in dense)
                                       for col in ('window_ns','step_ns')])


if __name__=='__main__':
    main()
