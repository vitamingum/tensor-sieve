"""Rebuild the local experiments. Use --quick for the dense sieve and summary only."""
from pathlib import Path
from statistics import median
from time import perf_counter_ns
import csv, subprocess,sys
from reverse_tensor import stages,positions
from audit_reverse import build,audit

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'results'
EXPONENTS=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89]


def run(target,name,lines,args=()):
    stream=''.join(' '.join(map(str,line))+'\n' for line in lines)
    result=subprocess.check_output([ROOT/'build'/('reverse_'+target),*args],input=stream,text=True)
    (DATA/('reverse_'+name+'.csv')).write_text(result)


def dense():
    out=[]
    for n in (49,100000,1000000):
        begin=perf_counter_ns()
        for key,v in stages(n):
            out.append([n,key,v.bit_count(),perf_counter_ns()-begin])
        prime=bytearray([1])*(n+1)
        prime[0]=prime[1]=0
        for p in range(2,n+1):
            if prime[p] and p*p<=n:
                prime[p*p::p]=bytes((n-p*p)//p+1)
        if list(positions(v))!=[i for i,x in enumerate(prime) if x]:raise AssertionError('dense mask')
    with (DATA/'reverse_masks.csv').open('w',newline='') as stream:
        writer=csv.writer(stream)
        writer.writerow(['limit','stage','ones','elapsed_ns'])
        writer.writerows(out)


def summary():
    for f in ('compare','windows'):
        with (DATA/('reverse_'+f+'.csv')).open() as stream:rows=list(csv.DictReader(stream))
        field='p' if f=='compare' else 'high'
        for key in sorted({int(r[field]) for r in rows}):
            group=[r for r in rows if int(r[field])==key]
            if len({r['lower_divisors' if f=='compare' else 'digest'] for r in group})!=1:raise AssertionError('disagree')
            fast,slow=[median(int(r['elapsed_ns']) for r in group if bool(int(r['cut']))==flag)*1e-6
                       for flag in (True,False)]
            print(f,key,round(fast,3),'ms vs',round(slow,3),'ms',round(slow/fast,2),'x')


if __name__=='__main__':
    dense()
    if '--quick' not in sys.argv:
        run('mersenne','mersenne',[(p,32) for p in EXPONENTS])
        run('mersenne','compare',[(p,c) for p in (61,67,73) for c in (32,0,0,32,32,0)])
        run('window','windows',[(2**p-min(100000,1<<(p//3)),2**p-1,c)
                               for p in (41,53,61) for c in (64,0,0,64,64,0)])
        run('prefix','queries',[(2,49)]+[(2,10**e) for e in [6,8,9,10,11,12,13,14]]+
                               [(2**61-100000,2**61-1)])
        build()
    summary()
    audit()
