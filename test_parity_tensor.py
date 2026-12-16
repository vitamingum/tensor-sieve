import unittest
from math import gcd,prod
from parity_tensor import (bound,certify,decode,direct,factors,fold,independent,jacobi,
                           predicted,progression,recover_residue,reduced_column,
                           rotate,support,widths)
from parity_study import records


class ParityTensor(unittest.TestCase):
    def test_complete_word(self):
        for n in range(3,1201,2):
            f=factors(n)
            for a in (-1,2,3,5,7,13):
                if jacobi(a,n)!=-1:continue
                x=direct(n,a)
                self.assertEqual(x,predicted(n,a,f),(n,a))
                self.assertEqual(x.bit_count(),support(a,f))
                self.assertEqual(x==(1<<n)-2,f=={n:1})
                if len(f)>1:
                    L=min(f)
                    self.assertLess(x.bit_count()*L*L,(n-1)*(L+1))
                    self.assertFalse(x&2)
                for m in (3,4,5,7,13):
                    self.assertEqual(fold(x,m),predicted(n,a,f,m))

    def test_rank_check(self):
        for m in range(3,42,2):
            for d in range(1,m):
                if gcd(d,m)!=1:continue
                w=reduced_column(d,m)
                v=w^rotate(w,d,m)
                self.assertIn(v,(1,(1<<m)-2))
                self.assertEqual(w^reduced_column(m-d,m),1)
        self.assertTrue(independent(23))
        self.assertFalse(independent(29))

    def test_fold_proof(self):
        for n in range(3,360,2):
            a=next((a for a in range(2,n) if jacobi(a,n)==-1),None)
            if a is None:continue
            self.assertEqual(certify(n,a),factors(n)=={n:1})
        for p in (3,5,7,11,13,17,19,23,29,31):
            n=(1<<p)-1
            b=bound(n)
            self.assertGreaterEqual(b,sum(factors(n).values()))
            plan=widths(n,b)
            t=b-(b%2==0)
            self.assertGreaterEqual(prod(plan),n if t==1 else n**(2*t))
            for m in plan:self.assertTrue(gcd(m,n)==1 and (t==1 or independent(m)))

    def test_rotation(self):
        for n in range(3,180,2):
            for d in range(1,n):
                if n%d:continue
                for m in range(3,24):
                    if gcd(m,n)==1:
                        self.assertEqual(recover_residue(n,m,progression(n,d,m)),d%m)
        for p,d in ((11,89),(23,178481),(29,486737)):
            n=(1<<p)-1
            rows=[(r['width'],r['mask']) for r in records('folds')
                  if r['p']==p and gcd(r['width'],n)==1]
            self.assertEqual(decode(n,rows),d)

    def test_blind_spots(self):
        self.assertEqual(direct(2047,-1,11),progression(2047,1,11))
        self.assertNotEqual(direct(2047,-1,3),progression(2047,1,3))
        self.assertEqual(direct(27,2).bit_count(),20)
        self.assertEqual(direct(27,2)&2,2)
        self.assertFalse(certify(27,2))
        self.assertEqual(sum(1 for i in range(5) if jacobi(i,9)==-1),0)

    def test_additive_flattening(self):
        # The rows of the bucketed addition table are linearly independent.
        for n in range(3,55,2):
            for m in range(2,10):
                if n%m==0:continue
                pivots={}
                for x in range(n):
                    row=sum(1<<(m*y+((x+y)%n)%m) for y in range(n))
                    while row:
                        j=row.bit_length()
                        if j not in pivots:
                            pivots[j]=row
                            break
                        row^=pivots[j]
                self.assertEqual(len(pivots),n)

    def test_record_family(self):
        for k in range(1,200):
            for s in (-1,1):self.assertEqual(jacobi(13,(9<<(6*k+3))+s),-1)
        for k in (22833448,22833508):
            for s in (-1,1):
                self.assertIn((9*pow(2,6*k+3,13)+s)%13,(5,6,7,8))
        L=10**9+1
        self.assertLess((L+1)*10**9,L*L)

    def test_input(self):
        for n,a in [(2,1),(1,1),(9,2),(55,5),(7,2)]:
            with self.assertRaises(ValueError):direct(n,a)
        with self.assertRaises(ValueError):recover_residue(15,3,0)
        with self.assertRaises(ValueError):certify((1<<31)-1,-1)


if __name__=='__main__':unittest.main()
