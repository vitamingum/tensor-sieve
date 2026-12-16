"""Independent exact replay for the two signed progression sieves.
The full reference method uses a dictionary and negative powers of 2, with
no quadratic or higher character filters. Zero in a factor column means unknown.
"""
import argparse
import csv
from pathlib import Path
from statistics import median
from proth_batch import primes
from record_twin import START

OUT=Path(__file__).resolve().parent/'results'
B=256
COUNT=B*B


def read(name):
    with (OUT/name).open() as f:
        return list(csv.DictReader(f))


def reference(limit):
    # For i=u+Bv, require (2^-30)^u = +/-9*2^(n0+30Bv).
    # Keep the first occurrence, then recover all repetitions by the order.
    least=[[0,0] for _ in range(COUNT)]
    hits=total=0
    for p in primes(limit):
        if p<=3:
            continue
        g=pow(2,-30,p)
        baby={}
        a=1
        for u in range(B):
            baby[a]=u
            a=a*g%p
            if a==1:
                break
        period=len(baby)
        jump=pow(2,30*B,p)
        z=9*pow(2,START,p)%p
        for v in range(0,COUNT,B):
            for sign,x in enumerate((z,p-z)):
                u=baby.get(x)
                if u is not None:
                    for i in range(v+u,v+B,period):
                        if not least[i][sign]:
                            least[i][sign]=p
                        hits+=1
                        total+=p*(2*i+sign+1)
            z=z*jump%p
    return least,hits,total


def data(size):
    pairs=[]
    with (OUT/f'orbit_{size}.csv').open() as f:
        for i,row in enumerate(csv.DictReader(f)):
            if int(row['n'])!=START+30*i:
                raise ArithmeticError('exponent mismatch')
            pairs.append([int(row['minus']),int(row['plus'])])
    if len(pairs)!=COUNT:
        raise ArithmeticError('missing pair')
    return pairs


def audit(size,full=False):
    limit={'small':1<<18,'full':1<<24}[size]
    pairs=data(size)
    qset={x for row in pairs for x in row if x}
    if qset-set(primes(limit)):
        raise ArithmeticError('improper prime or bound')
    for i,pair in enumerate(pairs):
        for e,p in zip((-1,1),pair):
            if p and (9*pow(2,START+30*i,p)+e)%p:
                raise ArithmeticError('incorrect factor')
    times=read(f'orbit_{size}_times.csv')
    if len({(row['hits'],row['sum'],row['checksum']) for row in times})!=1:
        raise ArithmeticError('inconsistent native runs')
    if full:
        want,hits,total=reference(limit)
        if pairs!=want or hits!=int(times[0]['hits']) or total!=int(times[0]['sum']):
            raise ArithmeticError('independent replay failed')
    med={j:median(int(row['ns']) for row in times if int(row['method'])==j)
         for j in sorted({int(row['method']) for row in times})}
    return (sum(bool(a) for a,b in pairs),sum(bool(b) for a,b in pairs),
            sum(not (a or b) for a,b in pairs),med)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--full',action='store_true')
    args=ap.parse_args()
    for size in ('small','full'):
        print(size,audit(size,args.full),flush=True)
