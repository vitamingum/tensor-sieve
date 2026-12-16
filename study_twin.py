"""Run bounded searches by tensor support, replay the short witnesses and compare costs."""
import csv
from math import isqrt
from pathlib import Path
from statistics import median
import subprocess
import sys
from quarter_proth import bound, cube_case, cube_root
from proth_batch import primes
from twin_tensor import generate,verify,ks

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
PROGRAM=ROOT/'build'/'twin_generator'


def sieve(n,count=150000,cutoff=200000):
    """Both progressions of admissible k in 1..462*count. Sieves both signs."""
    if n<32 or not 3<=cutoff<(1<<n)-1 or 462*count+2 >= (1<<n):
        raise ValueError('invalid sieve range')
    starts=sorted(ks(n,462))
    if len(starts)!=2:
        raise ArithmeticError('admissible progressions')
    active=[bytearray([1])*count for _ in starts]
    for p in primes(cutoff):
        if 462%p==0:
            continue
        d=pow(462,-1,p)
        u=pow(2,-n,p)
        for k,mask in zip(starts,active):
            for s in (u,-u):
                i=(s-k)*d%p
                if i<count:
                    mask[i::p]=bytes(1+(count-1-i)//p)
    return [k+462*i for i in range(count) for k,mask in zip(starts,active) if mask[i]]


def first(n):
    survivors=sieve(n)
    rows=''.join(f'{n} {k}\n' for k in survivors)
    result=subprocess.check_output([PROGRAM,'first'],input=rows,text=True)
    print('search',n,len(survivors),result.strip(),flush=True)
    if result.startswith('no pair'):
        return n,"",len(survivors),len(survivors),""
    m,k,num,elapsed=result.strip().split(',')
    assert n==int(m) and survivors[int(num)-1]==int(k)
    return n,int(k),len(survivors),int(num),elapsed


def search(ns):
    rows=[]
    for n in ns:
        rows.append(first(n))
        with (OUT/'twin_search.csv').open('w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['n','k','sieve_survivors','packed_tests','packed_seconds'])
            w.writerows(rows)


def check_negative_divisors():
    cases=trials=sq=cu=0
    for n in range(24,85):
        for k in range(1,32,2):
            try:
                r=bound(n,k.bit_length()).r
            except ValueError:
                continue
            x=1<<r
            m=k<<n
            expected=set()
            if isqrt(m)**2==m:
                expected.add(isqrt(m)-1)
                sq+=1
            if cube_case(n,k):
                expected.add(cube_root(m)-1)
                cu+=1
            got=set()
            for sign in (-1,1):
                ds=range(x+sign,isqrt(m-1)+1,x)
                trials+=len(ds)
                got.update(d for d in ds if (m-1)%d==0)
            if got!=expected:
                raise ArithmeticError((n,k,r,expected,got))
            cases+=1
    return cases,trials,sq,cu


def jacobi(a,m):
    """Binary quadratic reciprocity. Used for an independent choice of bases."""
    if m<1 or m%2==0:
        raise ValueError('positive odd modulus required')
    a%=m
    result=1
    while a:
        while not a%2:
            if m%8 in (3,5):
                result=-result
            a//=2
        if a%4==3 and m%4==3:
            result=-result
        a,m=m%a,a
    return result if m==1 else 0


def independent(n,k,sign):
    """Plus by Proth, minus by a different Lucas parameter and extension-ring powering."""
    N=(k<<n)+sign
    if sign==1:
        a=next(a for a in range(2,10000) if jacobi(a,N)==-1)
        return a,pow(a,(N-1)//2,N)==N-1
    a=next(a for a in range(3,10000) if a!=9 and jacobi(a-2,N)==1 and jacobi(a+2,N)==-1)
    # Z^2=aZ-1. Check Z^((N+1)/2)=-1, so every factor is +/-1 mod 2^n.
    def mul(x,y):
        u,v=x
        r,s=y
        return ((u*r-v*s)%N,(u*s+v*r+a*v*s)%N)
    z=(1,0)
    for bit in bin((N+1)//2)[2:]:
        z=mul(z,z)
        if bit=='1':
            z=mul(z,(0,1))
    return a,z==(N-1,0)


def positives():
    with (OUT/'twin_search.csv').open() as f:
        return [(int(r['n']),int(r['k'])) for r in csv.DictReader(f) if r['k']]


def certificates():
    for n,k in positives():
        level=bound(n,k.bit_length()).r-2
        result=generate(n,k,level)
        if result.signs()!=(-1,1):
            raise ArithmeticError('pair mismatch')
        for sign,(N,root) in zip(result.signs(),result.certificates()):
            a,ok=independent(n,k,sign)
            if not ok or not verify(n,k,sign,level,root):
                raise ArithmeticError('independent check failed')
            yield n,k,sign,len(str(N)),a,level,hex(root)


def write_certificates():
    with (OUT/'twin_witness.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['n','k','sign','digits','independent_base','level','root_hex'])
        w.writerows(certificates())


def benchmark():
    # Include one positive, one arbitrary admissible k, and a sieved k per size.
    cases=[(n,v) for n,k in positives() for v in (k,min(ks(n,500)),sieve(n,100,1000)[0])]
    rows=''.join(f'{n} {k}\n' for n,k in cases)
    data=subprocess.check_output([PROGRAM,'bench'],input=rows,text=True)
    (OUT/'twin_timing.csv').write_text(data)
    with (OUT/'twin_timing.csv').open() as f:
        r=list(csv.DictReader(f))
    print('median paired times',median(int(x['packed_ns'])/int(x['separate_ns']) for x in r))
    for n,k in positives():
        p=[x for x in r if int(x['n'])==n]
        print(n,median(int(x['packed_ns']) for x in p),median(int(x['separate_ns']) for x in p))


if __name__=='__main__':
    if sys.argv[1:2]==['search'] and len(sys.argv)>2:
        search([int(i) for i in sys.argv[2:]])
    elif sys.argv[1:]==['audit']:
        print('minus divisor checks',check_negative_divisors())
        write_certificates()
        benchmark()
    else:
        raise SystemExit('use search EXPONENT ... or audit')
