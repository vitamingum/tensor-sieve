"""Rank-two projections, checkpoint correctness and PrimeNet snapshot audits."""
from collections import Counter
import csv
from math import gcd
from pathlib import Path
import re
from statistics import median
import unittest

from double import iterate, depth
from rank_two import Projector, construct, explicit_matrix, top
from score import certified_factors, prime
from degree_bound import interpolate_check, multiseed
from tensor_witness import matrix_rank, rank_one_coeffs, square
from tools.ll_bench import reduced
from verify import rows

ROOT=Path(__file__).resolve().parent


class DownwardTests(unittest.TestCase):
    def test_equality_cases(self):
        self.assertEqual(interpolate_check(13,3,2),(64,2))
        self.assertEqual(interpolate_check(13,4,2),(1024,2))
        self.assertEqual(multiseed(13,3,2),(4096,4))
        self.assertEqual(multiseed(13,2,3),(1024,6))

    def test_boundary_exact(self):
        # Form the ordinary product with 1-aZ+Z² and fold by Z^m = -1.
        for n in (13,17,19,23,29,31):
            N=(1<<n)-1
            for s in range(1,min(depth(n),6)+1):
                for a in (0,1,2,3,4,10,31,construct(n).a):
                    P=Projector(n,s,a)
                    m=2<<s
                    values=list(rank_one_coeffs(a,s,N,m))
                    self.assertEqual(tuple(values[:2]),P.first_pair())
                    poly=[0]*(m+2)
                    for j,c in enumerate(values):
                        poly[j]+=m*c
                        poly[j+1]-=a*m*c
                        poly[j+2]+=m*c
                    self.assertTrue(all(t%N==0 for t in poly[2:m]))
                    boundary=tuple((poly[i]-poly[m+i])%N for i in (0,1))
                    self.assertEqual(P.boundary(),boundary)
                    self.assertEqual(gcd(N,*boundary),gcd(N,iterate(a,s,N)))

    def test_decimation(self):
        for n in (13,17,19,23,29,31):
            for s in (2,3,4,6):
                for a in (4,10,23):
                    r=Projector(n,s,a)
                    r1=r.descend()
                    self.assertEqual([r1.coeff(j) for j in range(1<<s)],
                                     [2*r.coeff(2*j)%r.N for j in range(1<<s)])
                    self.assertEqual(r.descend(s-1),r1.descend(s-2))
        with self.assertRaises(ValueError):
            top(13,2)
        with self.assertRaises(ValueError):
            top(15)

    def test_rank_and_closure(self):
        # Rank two is insufficient without boundary closure. An unchecked
        # truncation usually has a different wrapped Hankel rank.
        for n in (13,17,19,31):
            for seed in (4,10):
                p=construct(n,seed)
                m=2<<p.s
                values=list(rank_one_coeffs(p.a,p.s,p.N,m))
                self.assertEqual(square(values,p.N),values)
                self.assertEqual(matrix_rank(sum(explicit_matrix(n,p.s,p.a),[]),m,p.N),2)
                self.assertTrue(p.verify())
        self.assertNotEqual(matrix_rank(sum(explicit_matrix(13,2,4),[]),8,8191),2)
        self.assertEqual(construct(31,10).a,472209806)
        self.assertNotEqual(construct(61,10).a,1801831755116581469)

    def test_prime_and_composite_controls(self):
        for n,factors in certified_factors():
            if n<13:
                continue
            for seed in (4,10):
                p=construct(n,seed)
                self.assertEqual(p.verify(),len(factors)==1)
                self.assertEqual(gcd(p.N,*p.boundary()),p.N if p.verify() else 1)
                self.assertEqual(p.a,iterate(seed,n-2-p.s,p.N))
                v,w=p.first_pair()
                self.assertEqual(2*w*pow(v,-1,p.N)%p.N,p.a)

    def test_saved_downward(self):
        data=rows('projection_timings.csv')
        self.assertEqual(len(data),30)
        for n in (31,61,127,521,607,1279):
            subset={r['method']:r for r in data if int(r['n'])==n}
            self.assertEqual(subset['down']['a'],subset['prefix10']['a'])
            self.assertEqual(subset['down4']['a'],subset['prefix']['a'])
            for r in subset.values():
                self.assertEqual(iterate(int(r['a'],16),depth(n),(1<<n)-1),0)
                self.assertEqual(int(r['median_ns']),median(int(r[f'ns{i}']) for i in range(1,6)))
        gmp=rows('projection_gmp.csv')
        self.assertEqual(len(gmp),34)
        for a,b in zip(gmp[::2],gmp[1::2]):
            self.assertEqual(a['n'],b['n'])
            n=int(a['n'])
            self.assertEqual([int(a['seed']),int(b['seed'])],[10,4])
            for r in (a,b):
                self.assertTrue(prime(n))
                self.assertEqual(int(r['verifier_steps']),depth(n))
                self.assertEqual(int(r['producer_steps'])+depth(n),n-2)
                self.assertEqual(bool(int(r['pass'])),n not in (19949,44501,86249))
                if r['pass']=='1':
                    x=int(r['hex_witness'],16)
                    self.assertLess(x,(1<<n)-1)
                    if n<=3217:
                        self.assertEqual(x,construct(n,int(r['seed'])).a)
                else:
                    self.assertEqual(r['hex_witness'],'')

    def test_ll_timings(self):
        logs=ROOT/'results'/'ll_gpu'
        data=rows('ll_gpu/steps.csv')
        self.assertEqual([(r['layout'],r['repeat']) for r in data],
                         [('selected','0'),('default','0'),('default','1'),('selected','1')])
        self.assertEqual(len({r['sha256'] for r in data}),1)
        for r in data:
            text=(logs/(r['layout']+'-'+r['repeat']+'.log')).read_text()
            self.assertRegex(text,r'150000001\s+1000 d9243fa1a3d728b6 '+re.escape(r['us_per_step'])+' ETA')
            self.assertEqual(int(r['mod_q']),reduced())
        jac,=rows('projection_jacobi.csv')
        self.assertEqual(int(jac['residue_mod_q']),reduced())
        self.assertEqual(int(jac['jacobi']),-1)

    def test_snapshot(self):
        with (ROOT/'data/status_150m.csv').open() as f:
            data=list(csv.DictReader(f))
        self.assertEqual([int(r['n']) for r in data],
                         [p for p in range(150000001,150010000,2) if prime(p)])
        self.assertEqual(Counter(r['status'] for r in data),
                         {'factor':356,'PRP':145,'LL':2,'untested':28})
        for r in data:
            if r['status']=='factor':
                n,q=int(r['n']),int(r['verified_divisor'])
                self.assertTrue(1<q and q.bit_length()<n and pow(2,n,q)==1)
            if r['status']=='untested':
                self.assertEqual(r['assignment_table'],'1')
                self.assertEqual(r['untested_tf_bits'],'78')


if __name__=='__main__':
    unittest.main()
