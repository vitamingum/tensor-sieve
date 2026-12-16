"""Local experiments with signed divisor bounds and collisions of trace norms."""
import csv
from collections import Counter
from math import gcd,isqrt,prod
from pathlib import Path
from norm_witness import (norm, check_norm, check_kernel, odd_part_gcd,
                          classify_norm_gcd, quadratic_norm, graph_norm)
from quarter_proth import bound, scalar
from study_quarter import fixtures
from score import prime

ROOT = Path(__file__).resolve().parent/'results'


def kernel(x):
    for i in range(2,isqrt(x)+1):
        while x%(i*i)==0:
            x //= i*i
    return x


def parents(kind,count=128):
    seen = set()
    if kind == 'linear':
        for a in range(3,1000,2):
            key = kernel(a*a-4)
            if key not in seen:
                yield (-a,1)
                seen.add(key)
            if len(seen)==count:
                return
    elif kind == 'quadratic':
        for t in range(3,1000):
            for a in range(1,isqrt(4*t-1)+1):
                key = kernel(4*t-a*a)
                if key not in seen:
                    yield (t,-a,1)
                    seen.add(key)
                if len(seen)==count:
                    return
    raise ValueError('bad family or count')


def sweep(kind,j,count=128):
    ps = list(parents(kind,count))
    vals = [norm(j,h) for h in ps]
    assert min(vals)>0
    # Divide the parents by parity of the index, never compare a row to itself.
    G = odd_part_gcd(prod(vals[::2]), prod(vals[1::2]))
    c = [gcd(v,G) for v in vals]
    for i in range(0,count,2):
        if c[i]==1:
            continue
        for l in range(1,count,2):
            H = gcd(c[i],c[l])
            if H>1:
                tag = classify_norm_gcd(j,H)
                if tag.startswith('prime') and not prime(H):
                    raise ArithmeticError('false prime')
                yield kind,j,i,l,H,tag


def write(name,header,rows):
    with (ROOT/name).open('w',newline='') as f:
        w = csv.writer(f)
        w.writerow(header.split())
        w.writerows(rows)


def verify_minus():
    cases = trials = 0
    for n in range(24,85):
        for k in range(1,32,2):
            try:
                r = bound(n,k.bit_length()).r
            except ValueError:
                continue
            x,N = 1<<r,(k<<n)+1
            ds = range(x-1,isqrt(N)+1,x)
            cases += 1
            trials += len(ds)
            if any(N%d==0 for d in ds):
                raise ArithmeticError((n,k,r))
    return cases,trials


def witnesses():
    # This producer deliberately pays the conventional prefix.
    for n,r,ks in fixtures():
        if len(ks)!=32:
            continue
        for k in ks:
            N = (k<<n)+1
            z = pow(3,k<<(n-r),N)
            a = (z+pow(z,-1,N))%N
            h = [2*a,-a-2,1]
            result = check_kernel(n,k,r,h)
            first = check_norm(n,k,r,h)
            yes = scalar(n,k)
            if (result=='prime')!=yes or (first and not yes):
                raise ArithmeticError('witness mismatch')
            if isinstance(result,int) and not (1<result<N and N%result==0):
                raise ArithmeticError('bad factor')
            yield n,k,r,int(yes),result,int(first)


def blind_sweep():
    """Test the same 256 parent polynomials with no Proth-derived prefix."""
    for n,r,ks in fixtures():
        if len(ks)!=32:continue
        for k in ks:
            N=(k<<n)+1
            yes=scalar(n,k)
            for family in ('linear','quadratic','graph'):
                G=D=P=0
                for h in (parents(family) if family!='graph' else ((a,b) for a in range(1,17) for b in range(1,9))):
                    if family=='linear':
                        z=-h[0]
                        for _ in range(r-2):
                            z=(z*z-2)%N
                    elif family=='quadratic':
                        z=quadratic_norm(r-2,-h[1],h[0],N)
                    else:
                        z=graph_norm(r-2,*h,N)
                    g=gcd(z,N)
                    if g!=1:
                        if family != "graph":
                            assert z==norm(r-2,h,N)
                        G+=1
                        D+=int(g!=N)
                        P+=int(family=='graph' or check_kernel(n,k,r,h)=='prime')
                        if P and not yes:
                            raise ArithmeticError('false positive')
                yield n,k,r,int(yes),family,128,G,D,P


if __name__ == '__main__':
    blind = list(blind_sweep())
    write('norm_unseeded.csv','n k r base3_prime family attempts nonunit proper_factor certified',blind)
    print('unseeded tests and nonunits',sum(r[5] for r in blind),sum(r[6] for r in blind),flush=True)
    print('negative residue checks',verify_minus(),flush=True)
    ws = list(witnesses())
    print('Proth fixtures',len(ws),sum(w[3] for w in ws),sum(w[-1] for w in ws),flush=True)
    write('norm_proth.csv','n k r base3_prime kernel norm_hit',ws)
    rows = []
    for kind in ('linear','quadratic'):
        for j in range(3,13):
            hits = list(sweep(kind,j))
            rows.extend(hits)
            print(kind,j,len(hits),Counter(h[-1] for h in hits),flush=True)
    write('norm_collisions.csv','family j parent_i parent_l H status',rows)
    good = {r[-2] for r in rows if r[-1].startswith('prime')}
    print('distinct primes',len(good),max(good))
