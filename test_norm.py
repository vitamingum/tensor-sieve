"""Independent local linear algebra, positive and adversarial examples, replay."""
from collections import Counter
import csv
from math import gcd
import unittest

from gfn_audit import audit
from norm_witness import (check_kernel, check_norm, classify_norm_gcd, collision,
                          kernel_degree, norm, odd_part_gcd, graph_norm, check_graph,
                          check_quadratic, quadratic_norm)
from quarter_proth import bound
from score import prime
from study_norm import ROOT, parents, verify_minus, witnesses
from tensor_loss import matrix, tower, valuations
from test_round2 import determinant


def read(name):
    with (ROOT/name).open() as f:
        return list(csv.DictReader(f))


class NormChecks(unittest.TestCase):
    def test_signed_bound(self):
        self.assertEqual(verify_minus(),(397,17201916))
        self.assertEqual(bound(136279842,23).r,34079863)
        for fun in (check_kernel,check_norm):
            with self.assertRaises(ValueError):
                fun(24,1,8,[3,1])
            with self.assertRaises(ValueError):
                fun(128,295,30,[3,1])

    def test_direct_matrices(self):
        for j in range(2,5):
            F = tower(j)[-1]
            for h in ([1,0,1],[-4,1],[3,1,1],[-3,2,0,1],[2,1,1,1]):
                A = matrix(F,h)
                R = determinant(A)
                self.assertEqual(R,norm(j,h))
                self.assertEqual(R%85,norm(j,h,85))
                for q in (3,5,7,17,31):
                    vals = valuations(A,q)
                    C = 1<<(j+2)
                    f = next(i for i in range(1,1+(1<<j)) if pow(q,i,C) in (1,C-1))
                    self.assertTrue(all(v%f==0 for v in Counter(vals).values()))
                    self.assertEqual(kernel_degree(j,h,q),(sum(v>0 for v in vals),None))
        self.assertEqual(norm(2,[1,0,1]),49)
        self.assertEqual(kernel_degree(2,[1,0,1],7),(2,None))
        self.assertEqual(kernel_degree(2,[1,0,1],35),(None,7))

    def test_symmetric_collapse(self):
        for j in range(2,8):
            for t in range(1,j):
                F = tower(t)[-1]
                F[0] -= 4
                self.assertEqual(norm(j,F,997),pow(norm(j-t,[-4,1],997),1<<t,997))
                for q in (7,17,31,127):
                    self.assertEqual(kernel_degree(j,F,q)[0],
                                     (1<<t)*kernel_degree(j-t,[-4,1],q)[0])

    def test_prime_and_failed_witnesses(self):
        n,k,r = 128,295,42
        N = (k<<n)+1
        for extra in (0,1,2,3):
            z = pow(3,k<<(n-r-extra),N)
            a = (z+pow(z,-1,N))%N
            # Negative discriminant over Q. Two common roots mod N.
            h = [N-a*a%N,0,1]
            self.assertEqual(kernel_degree(r-2+extra,h,N)[0],2)
            self.assertEqual(check_kernel(n,k,r,h,extra),'prime' if extra else 'unresolved')
            if not extra:
                self.assertFalse(check_norm(n,k,r,h))
                self.assertTrue(check_norm(n,k,r,[2*a,-2-a,1]))
                self.assertEqual(check_kernel(n,k,r,[-a,1]),'prime')
                self.assertFalse(check_norm(n,k,r,[a*a,-2*a,1]))
                self.assertEqual(check_kernel(n,k,r,[a*a,-2*a,1]),'prime')
        self.assertEqual(check_kernel(n,k,r,[-2,1]),'unresolved')

    def test_no_opposite_pairs(self):
        for j in range(2,6):
            for a,b in ((1,0),(0,2),(2,1),(4,3),(-2,5)):
                h = [-b*c for c in tower(j-1)[-1]]
                h[0] -= a
                h[1] += 1
                self.assertEqual(norm(j,h),graph_norm(j,a,b))
                self.assertEqual(norm(j,h,85),graph_norm(j,a,b,85))
                self.assertEqual(norm(j,[b,-a,1],77),quadratic_norm(j,a,b,77))
        n,k,r = 128,295,42
        N = (k<<n)+1
        z = pow(3,k<<(n-r),N)
        x,y = [(pow(z,i,N)+pow(z,-i,N))%N for i in (1,3)]
        s,t = (x+y)%N,x*y%N
        self.assertEqual(kernel_degree(r-2,[t,-s,1],N)[0],2)
        self.assertEqual(check_kernel(n,k,r,[t,-s,1]),'unresolved')
        self.assertFalse(check_norm(n,k,r,[t,-s,1]))
        self.assertTrue(check_quadratic(n,k,r,s,t))
        with self.assertRaises(ValueError):
            check_quadratic(n,k,r,0,t)
        u = x
        for _ in range(r-3):
            u = (u*u-2)%N
        self.assertEqual(u*u%N,2)
        self.assertTrue(check_graph(n,k,r,x-7*u,7))
        self.assertFalse(check_graph(n,25,r,1,2))

    def test_proth_rows(self):
        records = read('norm_proth.csv')
        got = [list(map(str,row)) for row in witnesses()]
        self.assertEqual(got,[list(row.values()) for row in records])
        self.assertEqual(sum(row['kernel']=='prime' for row in records),10)
        blind = read('norm_unseeded.csv')
        self.assertEqual(sum(int(row['attempts']) for row in blind),61440)
        self.assertTrue(all(int(row['nonunit'])==0 for row in blind))

    def test_collisions(self):
        rows = read('norm_collisions.csv')
        expected = Counter({'prime-small':3059,'prime-cube':12,'square':33,'split':59,'unresolved':4})
        self.assertEqual(Counter(row['status'] for row in rows),expected)
        values = {}
        certified = set()
        for row in rows:
            j, i, l, H = (int(row[key]) for key in ('j','parent_i','parent_l','H'))
            key = row['family'],j
            if key not in values:
                values[key] = [norm(j,h) for h in parents(key[0])]
            self.assertEqual(H,odd_part_gcd(values[key][i],values[key][l]))
            tag = classify_norm_gcd(j,H)
            self.assertEqual(tag,row['status'])
            if tag.startswith('prime'):
                certified.add(H)
            if tag in ('split','square'):
                self.assertFalse(prime(H))
        self.assertEqual((len(certified),max(certified)),(83,1179649))
        self.assertTrue(all(prime(p) for p in certified))
        self.assertEqual(collision(6,[78,-1,1],[98,-2,1]),(301057,'prime-cube'))

    def test_window(self):
        # Exhaust every pair in the cube window for small conductors, both signs.
        for j in range(1,6):
            C = 1<<(j+2)
            for a in range(C, (C-1)**2+C, C):
                for u in (a-1,a+1):
                    for b in range(C,(C-1)**3//u+C+1,C):
                        for v in (b-1,b+1):
                            H = u*v
                            if H < (C-1)**3:
                                self.assertIn(classify_norm_gcd(j,H),('split','square'))
        # A number just congruent to 1 is not evidence of norm provenance.
        self.assertEqual(33%32,1)
        self.assertFalse(prime(33))

    def test_gfn(self):
        got = audit()
        self.assertEqual([list(map(str,row)) for row in got],
                         [list(row.values()) for row in read('gfn_candidates.csv')])
        self.assertEqual(len(got),171)
        self.assertEqual(sum(bool(row[3]) for row in got),55)
        self.assertEqual((got[0][2],got[-1][2]),(41024384,41044436))
        self.assertEqual(len(read('gfn_hits.csv')),65)
