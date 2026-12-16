"""Reproducible local tests for the exact verifier and optional randomized shortcut."""
import csv
from pathlib import Path
from statistics import median
from time import perf_counter_ns
import sys
from projected_links import Projection

ROOT=Path(__file__).resolve().parent
DEST=ROOT/'results'
CASES=((5893,-9),(13496,7),(35647,-9),(54486,7),(88066,7))
WORKERS=(1,2,4,8)
BLOCKS=32
RAND=10
csv.field_size_limit(1<<23)


def timed(fn):
    start=perf_counter_ns()
    value=fn()
    return perf_counter_ns()-start,value


def benchmark(cases=CASES,reps=3):
    with (DEST/'links_time.csv').open('w',newline='') as log,(DEST/'links_proof.csv').open('w',newline='') as cert:
        pw=csv.writer(cert)
        pw.writerow('n k blocks exact_hex random_blocks random_hex'.split())
        w=csv.writer(log)
        w.writerow('n k rep r depth exact_bytes rand_bytes direct_ns producer_ns one_ns two_ns four_ns eight_ns rand_ns'.split())
        for n,k in cases:
            p=Projection(n,k,True)
            results=[]
            for rep in range(reps):
                if not rep%2:
                    direct,ok=timed(p.direct)
                cost,(e,b)=timed(lambda:p.produce(BLOCKS,RAND if k>0 else None))
                if rep%2:
                    direct,ok=timed(p.direct)
                if not ok:
                    raise ArithmeticError('independent direct test failed')
                if rep==0:
                    first=e,b
                    pw.writerow([n,k,BLOCKS,e.hex(),RAND if b else 0,b.hex()])
                    cert.flush()
                elif first!=(e,b):
                    raise ArithmeticError('different witnesses')
                ts={}
                for workers in WORKERS[rep:]+WORKERS[:rep]:
                    ts[workers],ok=timed(lambda:p.exact(e,BLOCKS,workers))
                    if not ok:
                        raise ArithmeticError('exact verification failed')
                rtime=0
                if b:
                    rtime,ok=timed(lambda:p.random_check(b,RAND))
                    if not ok:
                        raise ArithmeticError('random check failed')
                ticks=[direct,cost]+[ts[i] for i in WORKERS]+[rtime]
                w.writerow([n,k,rep,p.r,p.depth,len(e),len(b),*ticks])
                log.flush()
                results.append(ticks)
                print(n,rep,round(direct/1e9,4),round(direct/ts[8],2),flush=True)
            vals=list(map(median,zip(*results)))
            print('medians',n,[round(v/1e9,5) for v in vals],
                  'speed',round(vals[0]/vals[5],2),flush=True)


def replay(native=True):
    with (DEST/'links_proof.csv').open() as f:
        for row in csv.DictReader(f):
            n,k=int(row['n']),int(row['k'])
            p=Projection(n,k,native)
            if not p.exact(bytes.fromhex(row['exact_hex']),int(row['blocks']),4):
                raise ArithmeticError('bad archived proof')
            if k>0 and not p.random_check(bytes.fromhex(row['random_hex']),int(row['random_blocks'])):
                raise ArithmeticError('bad archived contraction')
            print('verified',n,k,flush=True)


if __name__=='__main__':
    if sys.argv[1:]==['run']:
        benchmark()
    elif sys.argv[1:]==['check']:
        replay()
    else:
        raise SystemExit('choose run or check')
