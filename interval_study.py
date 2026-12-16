"""Regenerate the prefix checks and paired GMP timings."""
import csv
from io import StringIO
from math import prod
from pathlib import Path
from statistics import median
import subprocess
from prime_interval import Window,Center

WINDOWS=[(4,7,500),(6,11,300),(8,15,200),(16,31,30),(20,35,20),
         (32,63,2),(52,83,1),(64,95,1)]
RESULTS=Path('results')


def save(name,rows):
    with (RESULTS/('interval_'+name+'.csv')).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    RESULTS.mkdir(exist_ok=True)
    data=''.join(f'{a} {b} {batch}\n' for a,b,batch in WINDOWS)
    logs=subprocess.check_output(['build/interval_bench'],input=data,text=True)
    results=list(csv.DictReader(StringIO(logs)))
    save('timings',results)
    table=[]
    for a,b,_ in WINDOWS:
        direct=[(k,Center.family(k).evaluate()) for k in range(a,b+1)]
        found=next(((k,q) for k,q in direct if q),(None,()))
        w=Window(a,b)
        actual=w.first()
        if found!=(actual.k,actual.primes):raise AssertionError('binary result')
        if prod(n for _,q in direct for n in q)!=w.prefix(b):raise AssertionError('full product')
        row=dict(low=a,high=b,candidates=2*(b-a+1),first_k=actual.k,prime_product=prod(actual.primes),
                 modulus_bits=actual.modulus_bits,probes=len(actual.probes),setup_steps=actual.setup_steps,
                 path=' '.join(str(q.through)+('Y' if q.hit else 'N') for q in actual.probes))
        for mode in ('scan','binary'):
            cases=[x for x in results if int(x['low'])==a and int(x['high'])==b and x['method']==mode]
            if len(cases)!=7:raise AssertionError('repeats')
            for x in cases:
                if int(x['k'])!=(actual.k or 0) or int(x['prime_product'])!=prod(actual.primes):
                    raise AssertionError('native mismatch')
                if mode=='binary' and (int(x['steps'])!=actual.steps or int(x['probes'])!=len(actual.probes)):
                    raise AssertionError('work counts')
            row[mode+'_steps']=int(cases[0]['steps'])
            row[mode+'_us']=median(float(x['ns_per_call']) for x in cases)/1000
        row['binary_over_scan']=row['binary_us']/row['scan_us']
        table.append(row)
    save('summary',table)


if __name__=='__main__':main()
