"""Reproduce the dense, compressed and exponent-bound experiments. No downloads."""
import argparse
import csv
from math import prod
from pathlib import Path
from statistics import median
import sys
from time import perf_counter_ns

from double import depth, iterate
from score import prime, lucas_lehmer
from tensor_witness import (check_trace, contract, lift, matrix_rank,
                            rank_one_coeffs, sign_element)

ROOT=Path(__file__).resolve().parent
PRIME_FIXTURES=(13,17,19,31,61,89,107,127)
LARGER=(521,607,1279)
# Factored with GNU factor. Verified independently by trial division below.
FACTORS={
 13:[3,3,5,7,13],
 17:[3,5,17,257],
 19:[3,3,3,7,19,73],
 31:[3,3,7,11,31,151,331],
 61:[3,3,5,5,7,11,13,31,41,61,151,331,1321],
 89:[3,5,17,23,89,353,397,683,2113,2931542417],
 107:[3,107,6361,69431,20394401,28059810762433],
 127:[3,3,3,7,7,19,43,73,127,337,5419,92737,649657,77158673929]
}


def guard(flag, message):
    if not flag:
        raise ArithmeticError(message)


def powers():
    for n,fs in FACTORS.items():
        N=2**n-1
        m=N//2
        guard(lucas_lehmer(n) and prod(fs)==m and all(map(prime,set(fs))), n)
        roots=[0]
        indices=[]
        for _ in range(2):
            roots=[sign*pow(t+2,1<<(n-2),N)%N for t in roots for sign in (1,-1)]
            guard(len(set(roots))==len(roots) and
                  all(check_trace(r,len(indices)+1,N) for r in roots),n)
            # All 1+t and -1-t have the same squares.
            k=m
            for q in fs:
                if all(pow(1+t,2*(k//q),N)==1 for t in roots):
                    k//=q
            indices.append(m//k)
        s=depth(n)
        t=lift(n).a
        cost=0
        for _ in range(s-1):
            b=t*t%N
            order=m
            for q in fs:
                if pow(b,order//q,N)==1:
                    order//=q
            guard(pow(b,order,N)==1, n)
            least_power=(order+1)//2
            cost+=(least_power-1).bit_length()
            t=(b-2)%N
        yield dict(n=n,s=s,level1_index=indices[0],level2_index=indices[1],
                   least_L=k,min_tensor_products=(k-1).bit_length(),ll_prefix=n-2-s,
                   separate_root_min=cost,scalar_power_squares=(s-1)*(n-2))


def explicit():
    for n in range(13,62,2):
        if not prime(n):
            continue
        s=depth(n)
        N=2**n-1
        t=perf_counter_ns()
        e=sign_element(n,s)
        r=contract(e,N)
        ns=perf_counter_ns()-t
        accepted=r is not None
        guard(accepted==lucas_lehmer(n),n)
        a=rank=im=rank_e=rank_p=rank_one=''
        width=1<<((s+1)//2)
        if r:
            a,im,rank=r.trace(N),r.imag,r.rank_mod_N
            guard(rank%2==1 and check_trace(a,s,N),n)
            P=[((j==0)-x)*pow(2,-1,N)%N for j,x in enumerate(e)]
            rank_e=matrix_rank(e,width,N)
            rank_p=matrix_rank(P,width,N)
            rank_one=matrix_rank(list(rank_one_coeffs(a,s,N,len(e))),width,N)
        yield dict(n=n,s=s,d=1<<s,accepted=int(accepted),a=a,imag=im,rank=rank,
                   reshape_width=width,sign_rank=rank_e,projector_rank=rank_p,
                   singleton_rank=rank_one,build_ns=ns)


def lifted(large=True):
    for n in [p for p in range(13,128) if prime(p)]+(list(LARGER) if large else []):
        N=2**n-1
        s=depth(n)
        fast=lift(n)
        direct=lift(n,direct=True)
        accepted=not fast.rejected
        guard(accepted==(not direct.rejected)==lucas_lehmer(n),n)
        if accepted:
            guard(fast.a==direct.a and check_trace(fast.a,s,N),n)
        yield dict(n=n,s=s,accepted=int(accepted),a=fast.a if accepted else '',
                   direct_levels=direct.levels,scalar_levels=fast.levels,
                   direct_tensor_squares=direct.squarings,scalar_power_squares=fast.squarings,
                   ll_prefix=n-2-s)


def timings():
    for n in (31,61,127,521,607,1279):
        N=(1<<n)-1
        s=depth(n)
        methods={
          'ordinary': lambda: iterate(4,n-2-s,N),
          'pair': lambda: lift(n,True).a,
          'scalar': lambda: lift(n).a
        }
        times={key:[] for key in methods}
        for j in range(3):
            names=list(methods)
            for key in names[j:]+names[:j]:
                clock=perf_counter_ns()
                a=methods[key]()
                times[key].append(perf_counter_ns()-clock)
                guard(check_trace(a,s,N),n)
        for key,measurements in times.items():
            yield dict(n=n,method=key,ns1=measurements[0],ns2=measurements[1],
                       ns3=measurements[2],median_ns=median(measurements))


def two_steps():
    for n in range(13,4097):
        if prime(n):
            fast=lift(n,levels=2)
            # The partial screen alone cannot positively certify primality.
            yield dict(n=n,failed=int(fast.rejected),second_root=fast.a if not fast.rejected else '')


def write(rows, f):
    out=None
    for row in rows:
        if out is None:
            out=csv.DictWriter(f,fieldnames=list(row),lineterminator='\n')
            out.writeheader()
        out.writerow(row)
        f.flush()


if __name__=='__main__':
    tasks={'explicit':explicit,'lifted':lifted,'powers':powers,'timings':timings,'two':two_steps}
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('experiment',choices=tasks)
    args=parser.parse_args()
    write(tasks[args.experiment](),sys.stdout)
