"""Bounded local factor screen on the constant-witness family 9*2^(30t+13) +/- 1.
The two residues +1 and -1 in the mask produce a batch, never a primality result.
"""
from pathlib import Path
import csv
from decimal import Decimal,localcontext
from proth_batch import primes
from twin_tensor import trace,admissible
from quarter_proth import bound

START=136_279_843
COUNT=64
LIMIT=1<<24
OUT=Path(__file__).resolve().parent/'results'/'twin_record.csv'


def screen(start=START,count=COUNT,limit=LIMIT):
    if start%30!=13 or start<43 or count<1 or limit.bit_length()>start:
        raise ValueError('bad interval')
    least={}
    for p in primes(limit):
        if p<5:
            continue
        z=9*pow(2,start,p)%p
        step=(1<<30)%p
        for i in range(count):
            if z==1:
                least.setdefault((i,-1),p)
            elif z==p-1:
                least.setdefault((i,1),p)
            z=z*step%p
    return least


def merge(least):
    """Reconcile the independent native sieve and include the extra depth on row zero."""
    out=dict(least)
    with (OUT.parent/'twin_deep.csv').open() as f:
        records=list(csv.DictReader(f))
    assert len(records)==COUNT
    for i,row in enumerate(records):
        assert int(row['n'])==START+30*i and int(row['limit'])==(LIMIT if i else 1<<30)
        for col,e in [('minus',-1),('plus',1)]:
            q=int(row[col])
            if (q if q<=LIMIT else 0)!=least.get((i,e),0):
                raise ArithmeticError('sieve disagreement')
            if q:
                out[i,e]=q
    return out


def rows(least):
    seed=trace(9,9)
    for i in range(COUNT):
        n=START+30*i
        assert admissible(n,9)
        with localcontext() as ctx:
            ctx.prec=60
            z=Decimal(n)*Decimal(2).log10()+Decimal(9).log10()
            assert min(z-int(z),int(z)+1-z)>Decimal('1e-40')
            digits=int(z)+1
        for e in (-1,1):
            q=least.get((i,e),'')
            if q and (9*pow(2,n,q)+e)%q:
                raise ArithmeticError('bad factor')
            yield n,e,seed,bound(n,4).r-2,digits,(LIMIT if i else 1<<30),q,'composite' if q else 'unclassified'


if __name__=='__main__':
    got=merge(screen())
    with OUT.open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['n','sign','full_seed','short_level','digits','bound','least_factor','status'])
        w.writerows(rows(got))
    print('factors',len(got),'open pairs',[START+30*i for i in range(COUNT)
        if (i,-1) not in got and (i,1) not in got])
