"""Repeat the small exact checks and independently audit the native runs."""
import csv
from pathlib import Path
from math import gcd
from parity_tensor import (bound,widths,direct,progression,factors,decode,
                           predicted,support,recover_residue)
ROOT=Path(__file__).resolve().parent
DATA=ROOT/'results'


def records(name):
    with (DATA/f'parity_{name}.csv').open() as f:
        return [{k:int(v) for k,v in row.items()} for row in csv.DictReader(f)]


def save(name,rows):
    with (DATA/f'parity_{name}.csv').open('w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)


def main():
    info=[]
    for p in (3,5,7,11,13,17,19,23):
        n=(1<<p)-1
        b=bound(n)
        plan=widths(n,b)
        tried=[]
        mismatched=0
        for m in plan:
            tried.append(m)
            if direct(n,-1,m)!=progression(n,1,m):
                mismatched=m
                break
        info.append(dict(p=p,N=n,omega_cap=b,planned=len(plan),max_width=max(plan),
                         checked=len(tried),first_failure=mismatched,prime=int(not mismatched)))
    save('proofs',info)
    decoded=[]
    data=records('folds')
    for p in sorted({r['p'] for r in data}):
        n=(1<<p)-1
        pairs=[(r['width'],r['mask']) for r in data if r['p']==p and gcd(n,r['width'])==1]
        g=decode(n,pairs)
        if g is not None and not (1<g<n and n%g==0):raise AssertionError('divisor')
        prefix=next((j for j in range(1,len(pairs)+1) if decode(n,pairs[:j])==g),None) if g else None
        chosen=pairs[:prefix]
        decoded.append(dict(p=p,divisor=g or '',cofactor=n//g if g else '',
            widths=' '.join(str(m) for m,w in chosen),
            rotations=' '.join(str(recover_residue(n,m,w)) for m,w in chosen)))
    save('decoded',decoded)

    # Factor only for the subsequent independent audit.
    for row in records('scan'):
        n=row['N']
        f=factors(n)
        assert row['survivors']==support(-1,f)
        assert row['full']==row['unit_bit']==int(f=={n:1})
    for r in data:
        n=(1<<r['p'])-1
        assert r['mask']==predicted(n,-1,factors(n),r['width'])
    for r in records('blocks'):
        n=r['N']
        assert r['mask']==predicted(n,-1,factors(n),r['width'])
    for r in info:
        n=r['N']
        assert r['prime']==int(factors(n)=={n:1})
    print('Checked',len(info),'folded decisions and',len(records('blocks')),'block outputs')
    for r in decoded:
        if r['divisor']:print(r)


if __name__=='__main__':
    import sys,subprocess
    if sys.argv[1:]==['--blocks']:
        inputs=[]
        for p in (11,13,17,19,23,29,31,37,41):
            n=(1<<p)-1
            for m in ([3,5,7,11,13,17,19,23] if p<=23 else [3]):
                if gcd(m,n)==1:inputs.append(f'{n} {m}\n')
        result=subprocess.check_output([ROOT/'build/parity_blocks'],input=''.join(inputs),text=True)
        (DATA/'parity_blocks.csv').write_text(result)
    main()
