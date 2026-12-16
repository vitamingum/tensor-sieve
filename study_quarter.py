"""Generate small shared Proth experiments and compressed record-scale checks."""
import argparse
import csv
from collections import defaultdict
from math import prod, lcm
from pathlib import Path
from statistics import median

from proth_batch import N_EXP, COUNT, BOUND, verify, primes
from quarter_proth import bound, cube_case, cube_root, scalar

ROOT=Path(__file__).resolve().parent


def fixtures():
    small=list(primes(1024))
    for n in (128,192,256,384,512,768,1024,2048):
        ks=[k for k in range(7,1024,6) if not cube_case(n,k)
            and all(((k<<n)+1)%q for q in small)]
        for m in (2,4,8,16,32):
            if m*n>16384:
                break
            if len(ks)<m:
                raise ArithmeticError(n)
            yield n,bound(n,10).r,ks[:m]


def remaining():
    """Exact pairwise collisions on the archived survivors. No huge modulus stored."""
    least=verify(ROOT/'results/proth_profile.csv')
    left=[i for i in range(1,COUNT+1) if not least[i]]
    extra={}
    for q in primes(COUNT):
        if q<=BOUND:
            continue
        start=(-(1+pow(2,-N_EXP,q))*pow(6,-1,q))%q or q
        idx=[i for i in range(start,COUNT+1,q) if not least[i]]
        if len(idx)>1:
            for i in idx:
                k=6*i+1
                if (k*pow(2,N_EXP,q)+1)%q:
                    raise ArithmeticError(q)
                extra[i]=('shared',q)
    for i in left:
        if cube_case(N_EXP,6*i+1):
            extra[i]=('cube',cube_root(6*i+1))
    return left,extra


def write_remaining(folder):
    left,extra=remaining()
    b=bound(N_EXP,(6*COUNT+1).bit_length())
    print(b)
    ks=[6*i+1 for i in left if i not in extra]
    Pbits=N_EXP*len(ks)
    print('remaining',len(ks),'coefficient sum of bits',sum(k.bit_length() for k in ks),
          'product GiB at least',Pbits/(8*1024**3))
    with (folder/'proth_extra.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['i','k','reason','factor_or_cube_root'])
        for i,(label,u) in sorted(extra.items()):
            w.writerow([i,6*i+1,label,u])


def read_rows(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def replay(folder,full=True):
    rows=read_rows(folder/'shared_proth.csv')
    groups=defaultdict(list)
    for row in rows:
        groups[int(row['n']),int(row['count'])].append(row)
    found=set()
    points=0
    for n,r,ks in fixtures():
        group=groups.pop((n,len(ks)))
        if [int(d['repeat']) for d in group]!=list(range(4)) or any(int(d['r'])!=r for d in group):
            raise ValueError('incomplete timings')
        a=int(group[0]['lcm_witness_hex'],16)
        # Check every stored a on individual candidates by ordinary modular arithmetic.
        hits=[k for k in ks if pow(a,1<<(r-1),(k<<n)+1)==(k<<n)]
        G=prod((k<<n)+1 for k in hits)
        if any(int(d['g_hex'],16)!=G for d in group):
            raise ArithmeticError('decision mismatch')
        if full or n<=256:
            if hits!=[k for k in ks if scalar(n,k)]:
                raise ArithmeticError('Proth mismatch')
            if any(a%((k<<n)+1)!=pow(3,lcm(*ks)<<(n-r),(k<<n)+1) for k in ks):
                raise ArithmeticError('producer mismatch')
        found.update((n,k) for k in hits)
        points+=len(ks)
    if groups:
        raise ValueError('extra groups')
    print('memberships',points,'distinct positives',len(found),sorted(found))
    for size in (2,4,8,16,32):
        g=[x for x in rows if int(x['count'])==size]
        print('size',size,'median paired ratios',*[round(median(int(x[c])/int(x['scalar_ns']) for x in g),3)
              for c in ('lcm_ns','crt_ns','prefix_ns')])


def reduction_report(folder):
    for file in ['proth_redc.csv','proth_scale.csv']:
        rows=read_rows(folder/file)
        groups=defaultdict(list)
        for row in rows:
            groups[int(row['n']),int(row['k'])].append(row)
        for (n,k),g in groups.items():
            if len({(d['low64'],d['prime']) for d in g})!=1:
                raise ArithmeticError((n,k))
            a,b,c=[median(int(d[c]) for d in g)/1e6 for c in ('powm_ns','redc_ns','fold_ns')]
            print(n,k,'ms',round(a,5),round(b,5),round(c,5),'ratios',round(a/b,3),round(c/b,3))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mode',choices=['inputs','check','extra'])
    cli.add_argument('folder',nargs='?',type=Path,default=ROOT/'results')
    args=cli.parse_args()
    if args.mode=='inputs':
        for n,r,ks in fixtures():
            print(n,r,len(ks),*ks)
    if args.mode=='extra':
        args.folder.mkdir(exist_ok=True,parents=True)
        write_remaining(args.folder)
    if args.mode=='check':
        replay(args.folder)
        reduction_report(args.folder)
