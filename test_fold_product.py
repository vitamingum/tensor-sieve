"""Independent small tensor expansions, coverage and arithmetic checks."""
import csv
from math import gcd, isqrt
from pathlib import Path
import subprocess
import unittest
from fold_study import (run, retained, check_small, verify_status, normalize,
                        product, RESULTS, EXPONENTS)


def orbit_product(family,x,d,b,k):
    N=x**d+(-1 if family=='minus' else 1)
    omega=-2 if family=='minus' else x
    m=2*d
    return product((1-pow(omega,t,N)*pow(b,k,N) for t in range(m)),N)


def independent(rows,modulus):
    # No assumed pivot inverses.
    n=len(rows)
    A=[r.copy() for r in rows]
    for i in range(n):
        j=next((k for k in range(i,n) if A[k][i]%modulus),None)
        if j is None:return False
        A[i],A[j]=A[j],A[i]
        for k in range(i+1,n):
            A[k]=[(x*A[i][i]-y*A[k][i])%modulus for x,y in zip(A[k],A[i])]
    return True


class Tensor(unittest.TestCase):
    def test_expand_axis(self):
        for family,x,d in [('minus',2,11),('minus',2,13),('plus',8,4),('plus',2,8)]:
            N=x**d+(-1 if family=='minus' else 1)
            for b in (1,2,3,17,23,N):
                for k in range(1,10):
                    self.assertEqual(orbit_product(family,x,d,b,k),(1-pow(b,2*d*k,N))%N)

    def test_iff_all_seeds(self):
        for family,x,d,prime in [('minus',2,7,True),('minus',2,11,False),
                                ('plus',8,2,False),('plus',6,2,True),('plus',2,8,True)]:
            N=x**d+(-1 if family=='minus' else 1)
            k=(isqrt(N)-1)//(2*d)
            count=sum(gcd(b*product((orbit_product(family,x,d,b,i)
                                    for i in range(1,k+1)),N),N)==1 for b in range(1,N))
            self.assertEqual(count>0,prime)
            if prime:self.assertGreaterEqual(count,N-1-d*k*(k+1))

    def test_coverage(self):
        for family,d in [('minus',3),('minus',5),('plus',4)]:
            for K in range(401):
                kept=set(retained(family,d,K))
                expected=range(1,K+1)
                for k in expected:
                    if family=='minus' and k%4!=0 and (k+d)%4!=0:continue
                    self.assertTrue(any(j in kept for j in range(k,K+1,k)),(family,d,K,k))

    def test_second_axis_rank(self):
        for p,n in [(17,2),(19,3),(31,5),(61,12)]:
            N=2**p-1
            z=pow(3,2*p,N)
            self.assertTrue(all(pow(z,i,N)!=1 for i in range(1,n*n+1)))
            values=[product((1-pow(z,i+n*j,N) for i in range(1,n+1)),N)
                    for j in range(2*n+1)]
            self.assertTrue(independent([values[j:j+n+1] for j in range(n+1)],N))


@unittest.skipUnless(Path('build/fold_product').is_file(),'build the native tester')
class Fold(unittest.TestCase):
    def test_per_row_and_aggregate(self):
        for family,x,d in [('minus',2,11),('minus',2,13),('minus',2,29),
                           ('plus',2,32),('plus',24,4),('plus',8,4)]:
            for k in (0,1,2,3,5,8,9,11,16,23,64,73,513):
                for mode in ('dump','reduced'):
                    check_small(*run(mode,family,x,d,3,k))

    def test_literal_tensor_vs_native(self):
        for family,x,d in [('minus',2,11),('minus',2,17),('minus',2,23),('plus',12,4)]:
            N=x**d+(-1 if family=='minus' else 1)
            row,_=run('fold',family,x,d)
            values=[orbit_product(family,x,d,3,j) for j in range(1,int(row['K'])+1)]
            self.assertEqual(int(row['score']),int(row['weight'])*product(values,N)%N)

    def test_seed_and_limit(self):
        self.assertEqual(run('fold','minus',2,13,2)[0]['status'],'unresolved')
        self.assertEqual(run('fold','minus',2,11,23)[0]['factor'],'23')
        self.assertEqual(run('fold','minus',2,31,3,60)[0]['status'],'screened')
        for mode in ('fold','reduced'):
            self.assertEqual(run(mode,'minus',2,11,3)[0]['status'],'composite')
            self.assertEqual(run(mode,'minus',2,13,3)[0]['status'],'prime')
        for family,x,d in [('minus',2,9),('minus',3,13),('plus',4,3),('plus',3,4)]:
            with self.assertRaises(subprocess.CalledProcessError):
                subprocess.check_output(['build/fold_product','fold',family,str(x),str(d),'3','full'],
                                        stderr=subprocess.PIPE)

    def test_boundary(self):
        self.assertEqual(run('fold','minus',2,19,3,18)[0]['status'],'screened')
        self.assertEqual(run('fold','minus',2,19,3,19)[0]['status'],'prime')
        # Tiny K does not authorize a prime verdict, even on a large composite.
        self.assertEqual(run('fold','minus',2,29,3,1)[0]['status'],'screened')


class SavedRuns(unittest.TestCase):
    def test_benchmark_pairs(self):
        with (RESULTS/'fold_benchmark.csv').open() as f:rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),30)
        for j in range(0,len(rows),2):
            a,b=sorted(rows[j:j+2],key=lambda r:r['mode'])
            self.assertEqual((a['D'],a['K']),(b['D'],b['K']))
            N=2**int(a['D'])-1
            self.assertEqual(int(a['score'])*int(b['weight'])%N,int(b['score']))

    def test_results(self):
        with (RESULTS/'fold_survey.csv').open() as f:rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),74)
        for r in rows:
            verify_status(r)
            d,x=int(r['D']),int(r['x'])
            if r['family']=='minus':
                self.assertIn(d,EXPONENTS)
                prime=d in (3,5,7,13,17,19,31,61,89)
            else:
                prime=(d==4 and x in (2,4,6,16,20,24)) or d==16
            self.assertEqual(r['status'],'prime' if prime else 'composite')

    def test_retile(self):
        records=[]
        for variant in ('107','retile'):
            with (RESULTS/('fold_'+variant+'.csv')).open() as f:r=next(csv.DictReader(f))
            verify_status(r)
            self.assertEqual(r['status'],'prime')
            records.append(r)
        self.assertNotEqual(records[0]['chunks'],records[1]['chunks'])
        self.assertEqual(normalize(records[0]),normalize(records[1]))
        self.assertEqual(normalize(records[0]),160473229427119632799069458757040)


if __name__=='__main__':unittest.main()
