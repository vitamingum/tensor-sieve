"""Small-input checks and reproducible timings for the packed aggregate."""
import csv
from io import StringIO
from math import gcd, isqrt
from pathlib import Path
import subprocess
import sys

RESULTS=Path('results')
EXPONENTS=(3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89)


def run(mode,family,x,d,seed=3,k='full'):
    args=['build/fold_product',mode,family,str(x),str(d),str(seed),str(k)]
    output=subprocess.check_output(args,text=True)
    rows=[]
    if output.startswith('rows,'):
        dump,output=output.split('\n',1)
        rows=list(map(int,dump.split(',')[1:]))
    result=next(csv.DictReader(StringIO(output)))
    return result,rows


def save(name,rows):
    RESULTS.mkdir(exist_ok=True)
    with (RESULTS/('fold_'+name+'.csv')).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def product(items,n):
    result=1
    for x in items:result=result*x%n
    return result


def retained(family,d,k):
    """The two sets of selected indices, explicitly, for small audits."""
    if family=='plus':return list(range(k//2+1,k+1))
    return [i for i in range(1,k+1)
            if (i%4==0 and i>k//2) or ((i+d)%4==0 and i>k//4)]


def check_small(record,rows):
    """Check each scaled row without computing polynomial coefficients."""
    x,d,k,b=map(int,(record['x'],record['D'],record['K'],record['seed']))
    N=x**d+(-1 if record['family']=='minus' else 1)
    z=pow(b,2*d,N)
    terms=[1-pow(z,i,N) for i in range(1,k+1)]
    if record['mode']=='dump' and k:
        n=isqrt(k)
        if len(rows)!=k//n:raise AssertionError('row count')
        prefix=product(terms[:n],N)
        w=pow(z,n,N)
        for j,row in enumerate(rows):
            expected=prefix*pow(w,n*(n-1)//2+j*(j-1)//2,N)
            expected*=product(terms[j*n:(j+1)*n],N)
            if row!=expected%N:raise AssertionError(('row',record,j))
    if record['mode'] in ('reduced','retile'):
        kept=retained(record['family'],d,k)
        if len(kept)!=int(record['terms']):raise AssertionError('term count')
        terms=[terms[i-1] for i in kept]
    if int(record['score'])!=product(terms,N)*int(record['weight'])*gcd(b,N)%N:
        raise AssertionError(('score',record))
    verify_status(record)


def verify_status(row):
    x,d,k,b=map(int,(row['x'],row['D'],row['K'],row['seed']))
    N=x**d+(-1 if row['family']=='minus' else 1)
    g=gcd(int(row['score']),N)
    if g!=int(row['gcd']):raise AssertionError('gcd')
    if row['status']=='composite':
        f=int(row['factor'])
        if not (1<f<N and N%f==0):raise AssertionError('factor')
    elif row['status'] in ('prime','screened'):
        if g!=1 or gcd(b,N)!=1:raise AssertionError('nonunit')
        if (k>=(isqrt(N)-1)//(2*d))!=(row['status']=='prime'):
            raise AssertionError('coverage')
    elif row['status']!='unresolved' or g!=N:raise AssertionError('unexpected verdict')


def normalize(row):
    N=int(row['x'])**int(row['D'])+(-1 if row['family']=='minus' else 1)
    return int(row['score'])*pow(int(row['weight']),-1,N)%N


def survey():
    records=[]
    for family,x,d in ([('minus',2,p) for p in EXPONENTS]+
                       [('plus',x,4) for x in range(2,26,2)]+[('plus',2,16),('plus',2,32)]):
        for mode in ('fold','reduced'):
            result,_=run(mode,family,x,d)
            verify_status(result)
            records.append(result)
    save('survey',records)
    print('Verdicts',len(records),sorted(set(r['status'] for r in records)))
    for r in records:
        if r['status']=='unresolved':print('unresolved',r['family'],r['x'],r['D'])


def benchmark():
    records=[]
    for p in (31,47,53,59,61):
        for rep in range(3):
            paired=[]
            for mode in (('direct','fold') if rep%2==0 else ('fold','direct')):
                row,_=run(mode,'minus',2,p)
                verify_status(row)
                row['repeat']=rep+1
                records.append(row)
                paired.append(row)
            direct,fold=sorted(paired,key=lambda x:x['mode'])
            N=2**p-1
            if int(direct['score'])*int(fold['weight'])%N!=int(fold['score']):
                raise AssertionError('cross-check')
    save('benchmark',records)


def twice():
    records=[]
    for mode in ('reduced','retile'):
        row,_=run(mode,'minus',2,107)
        verify_status(row)
        records.append(row)
        print(mode,row['status'],row['chunks'],row['total_seconds'],normalize(row),flush=True)
    if normalize(records[0])!=normalize(records[1]):raise AssertionError('different products')
    save('107',[records[0]])
    save('retile',[records[1]])


if __name__=='__main__':
    if sys.argv[1:]==['107']:twice()
    elif sys.argv[1:]==['benchmark']:benchmark()
    else:survey()
