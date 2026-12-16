"""Raw carry tests and comparisons on known Lucas trajectories."""
from math import gcd
from statistics import median
import csv
from pathlib import Path
from proth_batch import primes
from prime_rungs import parameters,path

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
B=1<<32
M=B*B


def read(name):
    with (OUT/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def gate(x,n,k=9,target=2):
    m,e=divmod(n,32)
    c=k<<e
    N=(k<<n)-1
    if not m or not 0<=x<N or abs(target)>N or N%2==0:
        raise ValueError('unsupported square or target')
    d=[(x>>(32*i))%B for i in range(m)]+[x>>(32*m)]
    h=sum(d[i]*d[m-i] for i in range(m+1))
    h+=B*sum(d[i]*d[m+1-i] for i in range(1,m+1))
    z=(c*((x%M)**2-target)*pow(N,-1,M)-h)%M
    bound=(m+2)*B+2*c+4
    return z,bound,min(z,M-z)<=bound


def audit():
    rows=[]
    for r in primes(500):
        if r%30!=11 or r<=11:
            continue
        first,step=parameters(r)
        for i in range(64):
            k=first+step*i
            N,points,end=path(r,k)
            x=points[-1]
            z,limit,maybe=gate(x,r+2,k)
            prime=end==0
            if prime and not maybe:
                raise ArithmeticError('lost prime')
            if not prime and gcd(end,N)!=1:
                raise ArithmeticError('nonunit terminal value')
            rows.append((r,k,z,limit,int(maybe),int(prime)))
    with (OUT/'cut_rungs.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['r','k','carry_mod','bound','pass','prime'])
        w.writerows(rows)
    return rows


def dominance():
    # Pure integer inequalities in the actual-seed obstruction. No huge exponentiation.
    n=136279843
    D=2**23
    a=83778
    high=880*(3<<17)
    assert high-a==345946302
    assert 16*D<n and n+4<17*D
    # 2^16 < theta < 2^17, so 2600 < b < 5300.
    assert 2600*(1<<17)<high<5300*(1<<16)
    # b(1-4b/(a*(R'^2-4))) is more than b/2 since R' > a.
    assert 8*5300<a*(a*a-4)
    # ab*(8/D^2) > 2*eps*R^2.
    assert 8*a*2600*2**51 > 2*(a+5300)**2*D**2
    # (1-2^-51)^(2^56) <= e^-32 < 2^-40.
    assert 8**32 > 3**32*2**40
    assert 4*D<2**39
    return D,a,high


def report():
    def summary(rows,key):
        return median(int(r[key]) for r in rows)/1e6
    rows=read('cut_bench')
    for k in ('mix_ns','radix_ns','full_ns'):
        print(k,'median ms',summary(rows,k))
    print('ordinary / mixed',summary(rows,'full_ns')/summary(rows,'mix_ns'))
    for k in ('mix_pass','radix_pass'):
        print(k,sum(int(r[k]) for r in rows),'/',len(rows))
    for name in ('cut_rungs','cut_full'):
        rows=read(name)
        print(name,len(rows),'primes',sum(int(r['prime']) for r in rows),
              'excluded',sum(r['pass']=='0' for r in rows),
              'inconclusive composites',sum(r['pass']=='1' and r['prime']=='0' for r in rows))
    rows=[r for r in read('cut_fourth') if r['n']=='136279843']
    print('three-step trials',len(rows),'filtered',sum(r['pass']=='0' for r in rows))
    for k in ('setup_ns','gate_ns','two_steps_ns'):
        print(k,'median ms',summary(rows,k))
    print('with fallback, median ms',median(int(r['gate_ns'])+int(r['extra_ns']) for r in rows)/1e6)
    print('with setup and fallback, median ms',median(int(r['setup_ns'])+int(r['gate_ns'])+
                                                     int(r['extra_ns']) for r in rows)/1e6)
    print('real-seed dominance checks',dominance())


if __name__=='__main__':
    audit()
    report()
