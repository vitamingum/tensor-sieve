"""Independent checks of the determinant construction, contractions and study."""
import csv
from math import gcd
from pathlib import Path
import random
import unittest

from double import depth, iterate, verify_witness
from score import prime, lucas_lehmer, certified_factors
from tensor_witness import (check_trace, construct, contract, jacobi, lift, matrix_rank,
                            multiply_H, norm_down, rank_one_coeffs, sign_element, square)
from test_round2 import determinant
from witness_study import powers, PRIME_FIXTURES


def saved(name):
    with (Path(__file__).resolve().parent/'results'/f'tensor_{name}.csv').open() as f:
        return list(csv.DictReader(f))


def slow_product(x,y,m):
    d=len(x)
    z=[0]*d
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            z[(i+j)%d]+=a*b*(1 if i+j<d else -1)
    return [a%m for a in z]


def orient_reference(n,s):
    # Separate calculation in F_N[sqrt(3)] using the LL generator ONLY
    # to enumerate roots for testing. The construction never uses it.
    q=(1<<n)-1
    def mul(x,y):
        a,b=x
        c,d=y
        return ((a*c+3*b*d)%q,(a*d+b*c)%q)
    z=(2,1)
    for _ in range(n-2-s):
        z=mul(z,z)
    step=mul(mul(z,z),mul(z,z))
    x=z
    count=0
    y=(1,0)
    roots=set()
    for _ in range(1<<s):
        a=2*x[0]%q
        roots.add(a)
        if pow(1-a,q//2,q)==q-1:
            y=mul(y,x)
            count+=1
        x=mul(x,step)
    if len(roots)!=1<<s or x!=z:
        raise ArithmeticError('Bad independent generator')
    return 2*y[0]%q,count


class WitnessTests(unittest.TestCase):
    def test_packing(self):
        rng=random.Random(713)
        for m in (2,4,8,16,32):
            for N in (7,2047,8191,2**61-1):
                for v in ([N-1]*m,[rng.randrange(N) for _ in range(m)]):
                    self.assertEqual(square(v,N),slow_product(v,v,N))
                    h=[0]*m
                    h[0]=1
                    h[1]-=1
                    h[-1]+=1
                    self.assertEqual(multiply_H(v,N),slow_product(v,h,N))

    def test_relative_norm(self):
        # Norm down to Gaussian integers times its conjugate equals the
        # determinant of the full multiplication matrix over the base ring.
        rng=random.Random(992)
        for j in range(1,5):
            m=2<<j
            for N in (2047,8191):
                y=[rng.randrange(N) for _ in range(m)]
                matrix=[[y[(r-c)%m]*(1 if r>=c else -1) for c in range(m)]
                        for r in range(m)]
                u,v=norm_down(y,N)
                self.assertEqual((u*u+v*v)%N,determinant(matrix)%N)
                h=multiply_H([1]+[0]*(m-1),N)
                self.assertEqual(norm_down(h,N),(N-1,0))
                self.assertEqual(norm_down(sign_element(N.bit_length(),j),N),(N-1,0))

    def test_oriented_product(self):
        for n in (13,17,19,31):
            for s in range(1,depth(n)+1):
                result=construct(n,s)
                self.assertIsNotNone(result)
                self.assertEqual((result.trace(2**n-1),result.rank_mod_N),orient_reference(n,s))
        self.assertEqual(construct(31).trace(2**31-1),472209806)
        self.assertEqual(construct(31).rank_mod_N,33)
        self.assertIsNone(construct(23))
        with self.assertRaises(ValueError):
            construct(127)
        with self.assertRaises(ValueError):
            contract([0,1,0,0],8191)

    def test_singleton_projector(self):
        for n in (13,17,19,31):
            N=(1<<n)-1
            s=depth(n)
            a=lift(n).a
            p=list(rank_one_coeffs(a,s,N,2<<s))
            self.assertEqual(square(p,N),p)
            self.assertEqual(norm_down([((i==0)-2*x)%N for i,x in enumerate(p)],N),(N-1,0))
            self.assertEqual([(x-y)%N for x,y in zip(p,multiply_H(p,N))],
                             [a*x%N for x in p])
            self.assertEqual(matrix_rank(p,1<<((s+1)//2),N),2)
            self.assertEqual(p[1]*pow(p[0],-1,N)*2%N,a)

    def test_jacobi(self):
        for n in (13,17,19,31,61,89,107,127):
            N=(1<<n)-1
            for a in (-1,-17,0,2,91,33,137,648,185):
                self.assertEqual(jacobi(a,N)%N,pow(a,N//2,N))
        for p,fs in certified_factors():
            for a in (-1,2,3,-29,fs[0],17):
                expected=1
                for q in fs:
                    v=pow(a,q//2,q)
                    expected*=(-1 if v==q-1 else v)
                self.assertEqual(jacobi(a,2**p-1),expected)

    def test_pair_lifts(self):
        for n in range(13,128,2):
            if not prime(n):
                continue
            pair=lift(n,direct=True)
            fast=lift(n)
            self.assertEqual(pair.rejected,fast.rejected)
            self.assertEqual(not pair.rejected,lucas_lehmer(n))
            if not pair.rejected:
                self.assertEqual(pair.a,fast.a)
                self.assertTrue(verify_witness(n,pair.a))
                t=pair.a
                N=(1<<n)-1
                for _ in range(depth(n)):
                    self.assertEqual(jacobi(-1-t,N),-1)
                    t=(t*t-2)%N
                self.assertEqual(t,0)
        with self.assertRaises(ValueError):
            lift(11)
        self.assertEqual(lift(127).a,70570692573015013928358676484578175573)

    def test_content_gap(self):
        # Re-evaluate signs in every known residue field at the FULL
        # exponent (N-1)/2. Use manageable dimensions through n=43.
        for n,factors in certified_factors():
            if not 13<=n<=43:
                continue
            N=(1<<n)-1
            sign=sign_element(n,depth(n))
            v=square(sign,N)
            v[0]-=1
            self.assertEqual(gcd(N,*v),N if len(factors)==1 else 1)
            for q in factors:
                self.assertEqual(all(x%q==0 for x in v),len(factors)==1)

    def test_saved_witnesses(self):
        dense=saved('explicit')
        pair=saved('lifted')
        self.assertEqual([int(r['n']) for r in dense],[n for n in range(13,62) if prime(n)])
        self.assertEqual([int(r['n']) for r in pair],
                         [n for n in range(13,128) if prime(n)]+[521,607,1279])
        for r in dense+pair:
            n=int(r['n'])
            self.assertEqual(bool(int(r['accepted'])),lucas_lehmer(n))
            if int(r['accepted']):
                self.assertTrue(verify_witness(n,int(r['a'])))
        for r in dense:
            if int(r['accepted']):
                n=int(r['n'])
                a,count=orient_reference(n,int(r['s']))
                self.assertEqual((a,count),(int(r['a']),int(r['rank'])))
                self.assertEqual(int(r['projector_rank']),int(r['reshape_width']))
                self.assertEqual(int(r['singleton_rank']),2)

    def test_order_bounds(self):
        fresh=[{k:str(v) for k,v in r.items()} for r in powers()]
        self.assertEqual(fresh,saved('powers'))
        self.assertTrue(all(r['level2_index']=='1' for r in fresh))
        self.assertEqual([int(r['n']) for r in fresh],list(PRIME_FIXTURES))

    def test_screen_data(self):
        two=saved('two')
        screens=saved('screen')
        expected=[n for n in range(13,4097) if prime(n)]
        self.assertEqual([int(r['n']) for r in two],expected)
        self.assertEqual(len(screens),3*len(two))
        self.assertEqual(sum(r['failed']=='1' for r in two),545)
        for j in range(3):
            group=[r for r in screens if int(r['repeat'])==j]
            self.assertEqual([int(r['n']) for r in group],expected)
            for row,trial in zip(two,group):
                n=int(row['n'])
                for name in ('tower','ll','prp'):
                    self.assertGreater(int(trial[name+'_ns']),0)
                self.assertEqual(trial['tower_pass'],trial['ll_prime'])
                self.assertEqual(trial['prp_pass'],trial['ll_prime'])
                self.assertEqual(int(row['failed']),1-int(trial['tower_pass']))
                if row['second_root']:
                    self.assertTrue(check_trace(int(row['second_root']),2,(1<<n)-1))
                    if j==0:
                        self.assertTrue(lucas_lehmer(n))


if __name__=='__main__':
    unittest.main()
