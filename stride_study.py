"""Compare the original grid, integral stride, aspect ratio and sparse columns."""
from pathlib import Path
from statistics import median
import argparse
import csv
import io
import math
import subprocess
from axis_study import NATIVE, independent, exponents, read, run as baseline

ROOT=Path(__file__).resolve().parent
RESULT=ROOT/'results'/'stride_grid.csv'
TIMES=ROOT/'results'/'stride_times.csv'
BIG=ROOT/'results'/'stride_127.csv'
GRID_WHEEL=ROOT/'results'/'stride_127_wheel.csv'


def run(cases, wheel=True):
    data=''.join(' '.join(map(str,case))+'\n' for case in cases)
    cmd=[NATIVE, 'wheel' if wheel else 'stride']
    out=subprocess.run(cmd,input=data,text=True,capture_output=True,check=True)
    rows=list(csv.DictReader(io.StringIO(out.stdout)))
    keys=['p','seed','d','density']+(['period'] if wheel else [])
    if [tuple(int(r[k]) for k in keys) for r in rows]!=cases:
        raise ValueError('missing or mismatched result')
    return rows


def verify(row):
    p=int(row['p'])
    n=(1<<p)-1
    factor=int(row['factor'])
    if row['verdict']!=independent(p):
        raise ValueError(('Lucas comparison',row))
    if factor and (factor<=1 or factor>=n or n%factor):
        raise ValueError(('invalid factor',row))
    if row['verdict']=='composite' and not factor and row['via']!='count':
        raise ValueError(('missing factor',row))
    if int(row.get('fallback') or 0) or row['via'] in ('base','empty','count','spacing','tiny'):
        return
    width=int(row['width'])
    retained=int(row.get('retained') or width)
    if int(row['cells'])!=int(row['rows'])*retained:
        raise ValueError(('cell count',row))
    if not row.get('d'):return
    d,h,v,w=(int(row[k]) for k in ('d','H','V','w'))
    m=2*p
    if m**3*d*h**3*v**2<n or (d%3==0 and m*w%3!=2) or (d%4==0 and w%4):
        raise ValueError(('strip condition',row))
    period=int(row.get('period') or 1)
    turns,rem=divmod(width,period)
    phi=sum(math.gcd(j,period)==1 for j in range(period))
    left=sum(math.gcd(j,period)==1 for j in range(rem))
    if width!=3*v+period-1 or turns*phi+left!=retained:
        raise ValueError(('column alignment',row))
    if row['via'] in ('exact_line','exact_small'):return
    last=(math.isqrt(n)-1)//m
    cut=min(last,h*v)
    def admissible(r):
        if d%4==0 and (1+m*r)%8 not in (1,7):return False
        return d%3!=0 or (1+m*r)%3!=0
    classes=[r for r in range(1,d+1) if admissible(r)]
    small=sum((cut-r)//(d*3*v)+1 for r in classes if r<=cut)
    first=cut+1
    count=0
    while first<=last:
        radius=first//h
        end=min(last,h*(radius+1)-1)
        number=(end-first)//(2*radius+1)+1
        first+=number*(2*radius+1)
        count+=number
    if (small,count,small+count-int(row['full']))!=tuple(int(row[k]) for k in ('small_rows','blocks','rows')):
        raise ValueError(('row count',row))


def save(path,rows):
    for r in rows:verify(r)
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def matched():
    table=[]
    for p,repetitions in [(89,5),(107,3)]:
        methods=[('original',None),('stride',(12,100,1)),('wide',(12,50,1)),
                 ('wheel',(12,50,385 if p==89 else 5005))]
        for trial in range(repetitions):
            for label,case in methods:
                if case is None:row=baseline([(p,3)])[0]
                else:row=run([(p,3,*case)])[0]
                table.append(dict(method=label,trial=trial+1,**row))
            methods=methods[1:]+methods[:1]
    save(TIMES,table)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run',action='store_true')
    parser.add_argument('--large',action='store_true')
    args=parser.parse_args()
    if args.run:
        matched()
        save(RESULT,run([(p,3,12,50) for p in exponents(113)],False))
        if args.large:
            save(BIG,run([(127,3,12,50)],False))
            save(GRID_WHEEL,run([(127,3,12,50,5005)]))
    table=read(TIMES)
    grid=read(RESULT)+read(BIG)
    wheel=read(GRID_WHEEL)
    for row in table+grid+wheel:verify(row)
    if [int(r['p']) for r in grid]!=exponents(127):raise ValueError('coverage')
    print('exponents verified',len(grid))
    for p in [89,107]:
        for label in ['original','stride','wide','wheel']:
            group=[x for x in table if x['method']==label and int(x['p'])==p]
            r=group[0]
            times=[int(x['total_ns'])/1e6 for x in group]
            print(p,label,r['rows'],r.get('retained') or r['width'],r['cells'],
                  f'{median(times):.3f} ms ({min(times):.3f} to {max(times):.3f})')
    print(127,'wide',int(grid[-1]['total_ns'])/1e9,'s')
    print(127,'wheel',int(wheel[0]['total_ns'])/1e9,'s')


if __name__=='__main__':main()
