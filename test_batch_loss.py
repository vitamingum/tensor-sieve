"""Arithmetic tensor loss, batch progressions and non-Mersenne certificate checks."""
import csv
from fractions import Fraction
from math import gcd
from pathlib import Path
import unittest
import proth_batch as pb
import tensor_loss as tl
from score import certified_factors, score_ratio, prime
from test_round2 import determinant

RESULTS=Path(__file__).resolve().parent/'results'


class LocalLoss(unittest.TestCase):
    def test_matrix_score_in_witness_algebra(self):
        for p,fs in certified_factors():
            j=2
            f,h=next(tl.splits(p,j))
            m=tl.matrix(f,h)
            self.assertEqual(determinant(m),((1<<p)-1)**2)
            ratio=Fraction(1)
            for q in set(fs):
                v=tl.valuations(m,q)
                self.assertEqual(v,[0,0,fs.count(q),fs.count(q)])
                ratio*=4/sum(Fraction(1,q**e) for e in v)
            self.assertEqual(ratio,score_ratio(fs))

    def test_correlation(self):
        with (RESULTS/'tensor_contrast.csv').open() as f:
            raw=list(csv.reader(f))[1:]
        self.assertEqual(raw,[[str(x) if x is not None else '' for x in row]
                              for row in tl.fixtures()])
        a=3411827
        t=(1<<23)-1
        self.assertEqual(((a*a-2)**2-2)%t,0)
        self.assertEqual(gcd(1-(1<<11)*(a*a-2),t),47)
        self.assertEqual(gcd(1+(1<<11)*(a*a-2),t),178481)
        for p,q,j,x in [(5,31,3,4),(7,127,5,4),(23,47,2,3)]:
            f=tl.tower(j)[-1]
            for r in range(1,j+1):
                v=tl.valuations(tl.matrix(f,tl.prefix(j,x,r)),q)
                self.assertEqual(v.count(0),(1<<j)-(1<<r)+1)
        self.assertEqual(tl.contrast(tl.predicted(31,27,-126,1,(1<<31)-1)),
                         -Fraction((1<<30)-1,1<<30))

    def test_higher_valuations(self):
        # Force a lift of a=3 mod 47 through one extra digit.
        a=next(x for x in range(3,47**2,47) if ((x*x-2)**2-2)%47**2==0)
        self.assertEqual(tl.measure(23,2,a,1,47),tl.predicted(23,2,a,1,47))
        self.assertEqual(tl.contrast(tl.measure(23,2,a,1,47)),Fraction(23,24))


class ProthBatch(unittest.TestCase):
    def test_proth_reference(self):
        rows=list(pb.control_checks())
        self.assertEqual([sum(x) for x in zip(*rows)][1:],[1188,171,1017])
        with (RESULTS/'proth_small.csv').open() as f:
            self.assertEqual(rows,[tuple(map(int,row)) for row in list(csv.reader(f))[1:]])
        for n in [8,10]:
            for i in range(1,((1<<(n//2))-2)//6+1):
                k=6*i+1
                t=(k<<n)+1
                r=pb.depth(n,k)
                self.assertLess(t,1<<(3*r))
                self.assertFalse(pb.verify_witness(n,k,0))
                for a in range(1,100):
                    if pb.verify_witness(n,k,a):
                        self.assertTrue(prime(t))
                    if not prime(t):
                        self.assertEqual(gcd(pow(a,1<<(r-1),t)+1,t),1)
        self.assertTrue(pb.verify_witness(8, k=1, a=4))  # 4^4 = -1 mod 257
        self.assertFalse(pb.verify_witness(8,k=1,a=3))

    def test_local_profile_is_tensor_deficit(self):
        n=12
        count=430
        for q in pb.primes(100):
            if q<=3:
                continue
            d=Fraction()
            for i in range(1,count+1):
                t=((6*i+1)<<n)+1
                Q=1
                while t%(q*Q)==0:
                    Q*=q
                d+=1-Fraction(1,Q)
            self.assertEqual(pb.deficit(n,count,q),d)
        self.assertEqual(pb.profile(n,count,100)[0],pb.ordinary(n,count,100))
        for args in ((13,100,100),(10,300,100),(10,10,2048)):
            with self.assertRaises(ValueError):
                pb.profile(*args)

    def test_record_replay(self):
        a=pb.verify(RESULTS/'proth_profile.csv')
        self.assertEqual(a,pb.ordinary(pb.N_EXP,pb.COUNT,pb.BOUND))
        self.assertEqual(len(a)-a.count(0),921376)
        self.assertEqual(a[1],1451)
        self.assertEqual(a[7],0)
        self.assertEqual(pb.digit_count(pb.N_EXP,7),41024322)
        self.assertEqual(pb.digit_count(pb.N_EXP,6*pb.COUNT+1),41024328)
        self.assertEqual((pb.depth(pb.N_EXP,7),pb.depth(pb.N_EXP,6*pb.COUNT+1)),
                         (45426615,45426622))
