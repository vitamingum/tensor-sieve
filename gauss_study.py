"""Reproducible checks around the exponent-specific seed, with small calibration."""
import csv
from collections import Counter
from pathlib import Path
from statistics import mean
from double import FACTORS, depth, iterate
from exponent_seed import (double_symbols, first_zero, plan, small_symbol,
                           signed_p, prime, lucas_lehmer)
from rank_two import trace, fold
from tensor_witness import jacobi


def calibration(p=127, limit=4096):
    """h is unrestricted here. Only use a known prime with h smaller than N."""
    if p != 127 or not 1 <= limit <= 65536:
        raise ValueError('only a fixed calibration at 127')
    for h in range(1, limit+1):
        u = signed_p(p)*h*h
        J = small_symbol(u-1,p)
        a = 4*u-2
        j = first_zero(a,p,p-2)
        if J == -1 and (j is None or j > p-3) or J != -1 and j is not None:
            raise ArithmeticError(h)
        yield h,a,J,'' if j is None else j,'' if j is None else p-2-j


def full_distribution():
    for p in (13,17,19):
        if not lucas_lehmer(p):
            raise ArithmeticError(p)
        N = (1 << p)-1
        counts = Counter()
        for h in range(1,N):
            u = signed_p(p)*h*h
            if jacobi(u-1,N)==-1:
                j = first_zero(4*u-2,p,p-3)
                if j is None:
                    raise ArithmeticError((p,h))
                counts[p-2-j] += 1
        for gain in range(1,p-1):
            expected = 1 << (p-gain-1)
            if counts[gain] != expected:
                raise ArithmeticError((p,gain))
            yield (p,gain,expected,counts[gain])


def double_checks():
    """Test the theorem on known cases. For composites reduce modulo known factors."""
    for k in [5,7,13,17,19,31,61]:
        if not lucas_lehmer(k):
            raise ArithmeticError(k)
        p = (1 << k)-1
        a,J,last = plan(p)
        if J != -1 or last != p-4:
            raise ArithmeticError(k)
        row = [k,p,a,*double_symbols(k),last]
        if k <= 7:
            j = first_zero(a,p,last)
            s = depth(p)
            w = iterate(a,j-s,(1<<p)-1)
            if iterate(w,s,(1<<p)-1) or not lucas_lehmer(p):
                raise ArithmeticError(k)
            yield row+[j,s,w,'','']
        elif k in FACTORS:
            q = FACTORS[k]
            if not prime(q) or q.bit_length() >= p or pow(2,p,q) != 1:
                raise ArithmeticError(q)
            # Both characteristic roots are nonzero in F_(q^2). Reduce the index.
            v = trace(a,pow(2,last,q*q-1),q)[0]
            if v in (0,2,q-2) or k==13 and v!=iterate(a,last,q):
                raise ArithmeticError(k)
            yield row+['','','',q,v]
        else:
            yield row+['','','','','']


def analyse(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    cohort = [x for x in rows if x['repeat']=='0']
    want = [p for p in range(13,4097,2) if prime(p)]+[4253,4423,8191,9689,9941,11213,19937,19949]
    def fixed(r):
        return [tuple(x[c] for c in ('p','prime','path','steps','ll_steps')) for x in r]
    if [int(x['p']) for x in cohort]!=want or len(rows)!=4*len(want):
        raise ValueError('incomplete cohort')
    for x in cohort:
        p = int(x['p'])
        a,J,last = plan(p)
        ok = x['prime']=='1'
        path = x['path']
        j = int(x['steps'])
        if int(x['ll_steps'])!=p-2:
            raise ValueError(p)
        if path=='L' and J==1 and j==p-2:
            continue
        if path=='D' and not ok and J==-1 and j==last:
            continue
        if path=='O' and ok and J==-1 and p//2 < j+2 <= last+2 and fold(a,p,j)==0:
            continue
        raise ValueError(x)
    print(len(want),Counter(x['path'] for x in cohort))
    print('saved',sum(int(x['ll_steps'])-int(x['steps']) for x in cohort),
          'of',sum(int(x['ll_steps']) for x in cohort))
    totals = []
    for rep in range(4):
        group = [x for x in rows if int(x['repeat'])==rep]
        if fixed(group)!=fixed(cohort):
            raise ValueError('divergent runs')
        totals.append([sum(int(x[c]) for x in group)/1e9 for c in ('seed_ns','ll_ns')])
    print('average seconds, seed and LL',*map(mean,zip(*totals)))


if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    cli.add_argument('--screen',default='results/gauss_screen.csv')
    args=cli.parse_args()
    args.output.mkdir(exist_ok=True,parents=True)
    cal=list(calibration())
    print('gain including skipped',Counter(x[-1] for x in cal))
    for name,header,rows in [
        ('gauss_gain','h,a,J,zero_index,saved',cal),
        ('gauss_distribution','p,gain,expected,observed',full_distribution()),
        ('gauss_double','k,p,a,minus,plus,last,zero_index,s,witness,divisor,residue_at_last_mod_divisor',double_checks())
    ]:
        with (args.output/(name+'.csv')).open('w') as f:
            w=csv.writer(f,lineterminator='\n')
            w.writerow(header.split(','))
            w.writerows(rows)
    analyse(args.screen)
