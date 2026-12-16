"""Collect local one-coordinate timings and independently check the answers.

Use --run to regenerate through 113. Add --large to include p=127, which
can use several GiB. Without flags only the saved tables are read.
"""
import argparse
import csv
import io
import math
from pathlib import Path
from statistics import median
import subprocess

ROOT=Path(__file__).resolve().parent
NATIVE=ROOT/'build'/'axis_collision'
RESULT=ROOT/'results'/'axis_collision.csv'
LARGE=ROOT/'results'/'axis_127.csv'


def exponents(bound):
    return [p for p in range(3,bound+1,2) if all(p%d for d in range(3,math.isqrt(p)+1,2))]


def independent(p):
    n=(1<<p)-1
    s=4
    for _ in range(p-2):
        s=(s*s-2)%n
    return 'prime' if not s else 'composite'


def run(cases):
    text=''.join(f'{p} {base}\n' for p,base in cases)
    out=subprocess.run([NATIVE],input=text,text=True,capture_output=True,check=True)
    table=list(csv.DictReader(io.StringIO(out.stdout)))
    if [(int(r['p']),int(r['seed'])) for r in table]!=cases:
        raise ValueError('missing result')
    return table


def validate(row):
    p=int(row['p'])
    n=(1<<p)-1
    m=2*p
    l,w,small,blocks,full,rows,cells,d=map(int,(row[k] for k in
        ['L','width','small_rows','blocks','full','rows','cells','factor']))
    if not (m**3*(l-1)**5<n<=m**3*l**5 and w==3*l and cells==w*rows):
        raise ValueError(('incorrect dimensions',row))
    if independent(p)!=row['verdict']:
        raise ValueError(('wrong verdict',row))
    if d and not (1<d<n and n%d==0 and d%m==1):
        raise ValueError(('bad divisor',row))
    if row['verdict']=='composite' and not d and row['via']!='count':
        raise ValueError(('missing divisor',row))
    if row['via'] in ('grid','unit','cell','column','exact'):
        last=(math.isqrt(n)-1)//m
        cut=min(l*l,last)
        if small!=(cut+w-1)//w or rows+full!=blocks+small:
            raise ValueError(('incomplete grid',row))
        # Count all centers analytically for each constant radius.
        first=cut+1
        count=0
        while first<=last:
            radius=first//l
            stride=2*radius+1
            end=min(last,(radius+1)*l-1)
            number=(end-first)//stride+1
            count+=number
            first+=number*stride
        if count!=blocks:
            raise ValueError(('incorrect coverage',row))


def save(path,rows):
    for r in rows:validate(r)
    with path.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def read(path):
    with path.open() as f:return list(csv.DictReader(f))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run',action='store_true')
    parser.add_argument('--large',action='store_true')
    args=parser.parse_args()
    if args.run:
        cases=[(p,3) for p in exponents(113)]
        # Three samples at the more expensive proof endpoint, five at p=89.
        cases+=2*[(p,3) for p in [61,67,89,107]]+2*[(p,3) for p in [61,67,89]]
        save(RESULT,run(cases))
        if args.large:save(LARGE,run([(127,3)]))
    table=read(RESULT)
    if LARGE.exists():table+=read(LARGE)
    for row in table:validate(row)
    for p in sorted(set(int(r['p']) for r in table)):
        group=[r for r in table if int(r['p'])==p]
        r=group[0]
        ms=median(int(rec['total_ns']) for rec in group)/1e6
        print(p,r['verdict'],r['via'],r['factor'],r['cells'],len(group),f'{ms:.6f} ms')


if __name__=='__main__':main()
