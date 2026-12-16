"""Prime-length Lucas trajectories and the cyclic multiplication tensor."""
import csv
from math import gcd,isqrt
from pathlib import Path

from score import prime
from proth_batch import primes,digit_count
from twin_tensor import admissible,trace

OUT=Path(__file__).resolve().parent/'results'
R=136279841
COUNT=65536
BOUND=10**6


def parameters(r):
    if r%30!=11 or r<=11 or not prime(r):
        raise ValueError('need prime r = 11 mod 30, greater than 11')
    return 9+462*((-35*pow(1848,-1,r))%r),462*r


def order(r,x):
    if not prime(r) or x%r==0:
        raise ValueError('invalid subgroup')
    d=r-1
    for q in primes(isqrt(r-1)+1):
        while d%q==0 and pow(x,d//q,r)==1:
            d//=q
    # The only prime missed by trial division could be a single large factor.
    m=r-1
    for q in primes(isqrt(r-1)+1):
        while m%q==0:
            m//=q
    if m>1 and d%m==0 and pow(x,d//m,r)==1:
        d//=m
    return d


def min_support(r):
    s=isqrt(2*(r-1))-2
    while s*(s+3)<2*(r-1):
        s+=1
    return s


def screen(r=R,count=COUNT,bound=BOUND):
    start,step=parameters(r)
    if not 2<=bound<r or start+step*(count-1)>=1<<(min(r,128)):
        raise ValueError('outside screen range')
    least=[0]*count
    for q in primes(bound):
        if step%q==0:
            assert (start*pow(2,r+2,q)-1)%q
            continue
        i=(pow(2,-r-2,q)-start)*pow(step,-1,q)%q
        for j in range(i,count,q):
            if not least[j]:
                least[j]=q
    return [(j,start+step*j,q) for j,q in enumerate(least)]


def path(r,k):
    n=r+2
    if not admissible(n,k):
        raise ValueError('Lucas seed unavailable')
    N=(k<<n)-1
    x=trace(k,9,N)
    data=[]
    for _ in range(r):
        data.append(x)
        x=(x*x-2)%N
    return N,data,x


def root(r,N):
    # Called only after the deterministic zero test has proved N prime.
    if (N-1)%r:
        raise ValueError('the r-th roots do not split')
    for h in range(2,N):
        w=pow(h,(N-1)//r,N)
        if w!=1:
            return w
    raise ArithmeticError


def fourier(a,w,N):
    result=[]
    base=1
    for j in range(len(a)):
        v=0
        for z in reversed(a):
            v=(v*base+z)%N
        result.append(v)
        base=base*w%N
    return result


def audit(r,k):
    N,a,last=path(r,k)
    if last:
        return None
    w=root(r,N)
    f=fourier(a,w,N)
    powers=[pow(w,-j,N) for j in range(r)]
    for j in range(r):
        conv=sum(f[i]*f[(j-i)%r] for i in range(r))*pow(r,-1,N)%N
        if (powers[j]*(f[j]-a[0])-conv+(2*r if j==0 else 0))%N:
            raise ArithmeticError('Fourier boundary')
    return r,k,N,a[0],w,sum(x!=0 for x in f),min_support(r)


def study():
    assert prime(R)
    start,step=parameters(R)
    print('prime length',R,'order of 71',order(R,71),'minimum support',min_support(R))
    print('split progression',start,step)
    rows=screen()
    with (OUT/'rung_screen.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['index','k','factor'])
        w.writerows(rows)
    survivors=[k for i,k,q in rows if not q]
    print('composite',len(rows)-len(survivors),'unclassified',len(survivors),'first',survivors[0],
          'digits',digit_count(R+2,survivors[0]))
    trials=0
    examples=[]
    for r in primes(500):
        if r%30!=11 or r<=11:
            continue
        start,step=parameters(r)
        for i in range(64):
            trials+=1
            row=audit(r,start+step*i)
            if row:
                examples.append(row)
    print('small tests',trials,'prime examples',len(examples),'full rank',
          sum(row[0]==row[5] for row in examples))
    with (OUT/'rung_primes.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['r','k','prime','seed','root','rank','lower_bound'])
        w.writerows(examples)


if __name__=='__main__':
    study()
