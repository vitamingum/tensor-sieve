"""Independent arithmetic checks for the four-axis sieve and threshold ranks."""
from bisect import bisect_left
from itertools import product
from math import prod,isqrt
from pathlib import Path
import csv
from gfn_audit import digits,progression,D
from proth_batch import primes

ROOT=Path(__file__).resolve().parent
SIDE=32
X0=6469693230
PARTS=((0,1,2,3),(0,2,1,3),(0,3,1,2))


def axes():
    ps=iter(p for p in primes(2000) if p>=137)
    return tuple((v,)+tuple((2 if i==0 else 1)*next(ps) for _ in range(1,SIDE))
                 for i,v in enumerate((266,255,299,319)))


def base(grid,index):
    if not 0<=index<SIDE**4:raise ValueError('index')
    return prod(row[(index//SIDE**(3-i))%SIDE] for i,row in enumerate(grid))


def certs(path=None):
    path=path or ROOT/'results/tensor_join_hits.csv'
    with Path(path).open() as f:
        it=csv.reader(f)
        if next(it)!=['index','base','least_factor']:raise ValueError('header')
        for r in it:yield tuple(map(int,r))


def audit(path=None):
    grid=axes()
    qs=set(progression())
    if len(qs)!=142214:raise ArithmeticError('progression')
    k=-1
    count=0
    for i,v,q in certs(path):
        if not (k<i and v==base(grid,i) and q in qs and pow(v,D,q)==q-1):
            raise ArithmeticError((i,v,q))
        k=i
        count+=1
    return count


def extend(raw):
    """Check old factors were retained and store only additional certificates."""
    grid=axes()
    old={i:q for i,v,q in certs()}
    seen=set()
    with (ROOT/'results/tensor_join_extra.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['index','base','least_factor'])
        for i,x,q in certs(raw):
            if i in seen or base(grid,i)!=x:raise ArithmeticError('bad deep cell')
            seen.add(i)
            if i in old:
                if old[i]!=q:raise ArithmeticError('lost factor')
                continue
            if not (1<<44)<q<(1<<48) or pow(x,D,q)!=q-1:raise ArithmeticError('bad factor')
            w.writerow([i,x,q])
    if not old.keys()<=seen:raise ArithmeticError('omitted prior hit')
    return len(seen)-len(old)


def trace():
    q=247274277961729
    if not all(q%j for j in range(2,isqrt(q)+1)):raise ArithmeticError('not prime')
    x=X0
    with (ROOT/'results/tensor_factor_trace.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['step','residue'])
        for j in range(23):
            w.writerow([j,x])
            if j<22:x=x*x%q
    if x!=q-1:raise ArithmeticError('residue')


def cut(grid,side,split,g,j):
    a,b,c,d=[grid[i][:side] for i in split]
    L=sorted(u*v for u,v in product(a,b))
    R=sorted(u*v for u,v in product(c,d))
    if j<22:raise ValueError
    # g^(2^j) >= (uv)^D+1 exactly when uv < g^(2^(j-22)).
    t=g**(1<<(j-22))
    widths=[bisect_left(R,(t+u-1)//u) for u in L]
    uniq=sorted(set(widths))
    positive=sum(w>0 for w in uniq)
    bound=max(1,positive-1)
    if 0 in uniq:
        bound=positive+int(max(uniq)<len(R))
    elif max(uniq)<len(R):
        # In the presence of an untouched column, subtract it from the other
        # columns. The remaining nonzero widths already give independent rows.
        bound=positive
    return dict(side=side,split=''.join(str(i) for i in split),g=g,j=j,
                threshold=t,rows=len(L),changed=sum(widths),widths=len(uniq),rank_lower=bound)


def ranks():
    grid=axes()
    out=[cut(grid,n,split,23,j) for n in [4,8,16,32] for split in PARTS for j in [24,25,26]]
    return out


if __name__=='__main__':
    import sys
    grid=axes()
    print('digit range',digits(base(grid,0)),digits(base(grid,SIDE**4-1)),flush=True)
    print('certified',audit(),flush=True)
    if len(sys.argv)==2:print('additional',extend(sys.argv[1]))
    trace()
    r=ranks()
    with (ROOT/'results/tensor_join_rank.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=r[0].keys())
        w.writeheader();w.writerows(r)
    for row in r:
        if row['j']==25:print(row)
