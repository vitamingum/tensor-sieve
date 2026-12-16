"""Independent checks of the exponent-dependent seed and the sparse shift bound."""
import csv
from collections import Counter
from pathlib import Path
import unittest

from double import iterate, verify_witness
from exponent_seed import (gauss, prime, signed_p, lucas_lehmer, double_symbols,
                           first_zero, small_symbol, mersenne_symbol, decide, plan)
from gauss_study import calibration
from shift_bound import capacity, compress, excluded, height, parameters, rows
from tensor_witness import jacobi
from test_round2 import determinant

RESULTS = Path(__file__).resolve().parent/'results'


def records(name):
    with (RESULTS/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


class ExponentSeed(unittest.TestCase):
    def test_gauss_contraction(self):
        for p in range(3,200,2):
            if not prime(p):
                continue
            N = (1<<p)-1
            G = gauss(p)
            self.assertEqual(G,sum(jacobi(i,p)<<i for i in range(1,p))%N)
            self.assertEqual((G*G-signed_p(p))%N,0)
        for row in records('gauss_scale'):
            p = int(row['p'])
            self.assertTrue(prime(p))
            self.assertEqual(int(row['signed_square']),signed_p(p))
            self.assertEqual(int(row['ones_in_B']),p//2)
            if p<=10000:
                G = gauss(p)
                self.assertEqual(int(row['G_low64'],16),G%(1<<64))
                self.assertEqual(int(row['G_mod_18900000127']),G%18900000127)

    def test_reciprocity_without_full_size_numbers(self):
        for p in range(3,100):
            N=(1<<p)-1
            for j in range(0,130):
                self.assertEqual(mersenne_symbol(j,p),jacobi((1<<j)-1,N))
            for a in range(-85,86):
                self.assertEqual(small_symbol(a,p),jacobi(a,N))
        for k in (5,7,13,17,19,31,61,89,107,127,521,1279,8191):
            self.assertEqual(double_symbols(k),(-1,1))
        self.assertEqual(double_symbols(3),(1,-1))

    def test_prime_composite_and_fallback(self):
        for p in range(13,300,2):
            if not prime(p):
                continue
            ref=lucas_lehmer(p)
            for h in (1,2,3,7,11,p-1,p+1):
                self.assertEqual(decide(p,h)[0],ref,(p,h))
        self.assertEqual(decide(23,7),(False,'factor',47))
        self.assertEqual(decide(17)[1],'LL fallback')
        self.assertEqual(decide(17,2)[1],'LL fallback')
        for p in (13,17,19,31,127):
            with self.assertRaises(ValueError):
                plan(p,(1<<p)-1)

    def test_double_cases(self):
        for p,k,j in ((31,5,27),(127,7,114)):
            N=(1<<p)-1
            a,J,last=plan(p)
            b=pow(2,1+(p+k)//2,N)
            self.assertEqual((b*b-2+a)%N,0)
            self.assertEqual((J,last),(-1,p-4))
            self.assertEqual(decide(p),(True,'order',j))
            self.assertEqual(first_zero(b,p,p-3),j+1)
            self.assertNotEqual(iterate(a,j-1,N),0)
            self.assertEqual(iterate(a,j,N),0)
        for row in records('gauss_double'):
            p=int(row['p'])
            if row['divisor']:
                q=int(row['divisor'])
                self.assertLess(q.bit_length(),p)
                self.assertEqual(pow(2,p,q),1)
                self.assertNotIn(int(row['residue_at_last_mod_divisor']),(0,2,q-2))
            if row['witness']:
                self.assertTrue(verify_witness(p,int(row['witness'])))
        self.assertEqual(decide(8191),(False,'deadline',8187))

    def test_calibration_and_odd_powers(self):
        saved=records('gauss_gain')
        self.assertEqual([list(map(str,r)) for r in calibration()],
                         [list(r.values()) for r in saved])
        self.assertEqual([int(r['h']) for r in saved if int(r['saved'] or 0)>=11],[1,511])
        for p in (13,23,31,61,89,127):
            P=signed_p(p)
            for h in range(1,10):
                a=4*P*h*h-2
                h3=h*(4*P*h*h-3)
                self.assertEqual(4*P*h3*h3-2,a**3-3*a)
        counts=Counter()
        p=13
        N=(1<<p)-1
        for h in range(1,N):
            a,J,_=plan(p,h)
            if J==-1:
                counts[p-2-first_zero(a,p,p-3)]+=1
        self.assertEqual(counts,{g:1<<(p-g-1) for g in range(1,p-1)})
        for row in records('gauss_distribution'):
            self.assertEqual(int(row['observed']),1<<(int(row['p'])-int(row['gain'])-1))

    def test_gmp_comparison(self):
        saved=records('gauss_screen')
        first=[r for r in saved if r['repeat']=='0']
        self.assertEqual(len(first),567)
        self.assertEqual(len(saved),4*len(first))
        self.assertEqual(Counter(r['path'] for r in first),dict(L=301,O=14,D=252))
        self.assertEqual(sum(int(r['ll_steps'])-int(r['steps']) for r in first),288)
        for r in first:
            p=int(r['p'])
            if p<550:
                self.assertEqual(decide(p)[0],bool(int(r['prime'])))
            if r['path']=='D':
                self.assertEqual(int(r['steps']),plan(p)[2])
                self.assertEqual(r['prime'],'0')


class ShiftBound(unittest.TestCase):
    def test_thresholds(self):
        for p in (136279841,150000001,150005299):
            self.assertEqual([capacity(p,m) for m in [False,True]],[7,5])
            self.assertTrue(excluded(p,3,2,64,degree=6))
            self.assertFalse(excluded(p,3,2,64,degree=7))
        self.assertEqual([list(map(str,r)) for r in rows()],
                         [list(r.values()) for r in records('shift_bounds')])
        self.assertEqual(height(25*136279841),64)

    def test_small_lattices(self):
        for p,shifts,mixed in [(127,[i],False) for i in range(127)]+[
                (521,[i,j],False) for i in range(0,521,13) for j in range(0,521,17)]+[
                (1279,[i],True) for i in range(1279)]:
            h,c=parameters(p,len(shifts),mixed)
            k,r=compress(p,shifts,h,c)
            self.assertEqual(min(r),0)
            self.assertLess(h*(c*k+4*max(r)),p-1)
            self.assertTrue(all((u-r[0]-k*e)%p==0 for e,u in zip(shifts,r[1:])))
            N=(1<<p)-1
            x=sum(1<<e for e in shifts)
            x2=x*x*(signed_p(p) if mixed else 1)
            self.assertNotEqual((x2*x2-4*x2+2)%N,0)

    def test_norm_with_nontrivial_compression(self):
        # p=127, e=33. Lift A/B to 1/theta^28, theta^3=2.
        k,(b,a)=compress(127,[33],1,3)
        self.assertEqual((k,b,a),(3,28,0))
        # Multiplication matrix of A^4-4 A^2 B^2+2 B^4 in the power basis.
        mat=[[0]*k for _ in range(k)]
        for j in range(k):
            for coeff,e in ((1,4*a),(-4,2*(a+b)),(2,4*b)):
                power,i=divmod(j+e,k)
                mat[i][j]+=coeff<<power
        norm=abs(determinant(mat))
        self.assertTrue(0<norm<=1<<(3*k+4*b))
        self.assertLess(norm,(1<<127)-1)
