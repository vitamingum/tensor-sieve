"""Independent tensor, divisor, primality and experiment checks."""
import csv
from collections import Counter
from math import gcd, isqrt
from pathlib import Path
import unittest

from proth_batch import primes
from quarter_proth import bound
from score import prime
from study_twin import certificates,check_negative_divisors,jacobi,sieve
from tensor_loss import tower,matrix
from test_round2 import determinant
from twin_tensor import (admissible,constant,generate,joint_projector,ks,
                         projector,sign_projector,trace,verify)

OUT=Path(__file__).resolve().parent/'results'


def read(name):
    with (OUT/name).open() as f:
        return list(csv.DictReader(f))


def matmul(A,B,H):
    cols=list(zip(*B))
    return [[sum(x*y for x,y in zip(row,col))%H for col in cols] for row in A]


class PairedTensor(unittest.TestCase):
    def test_rank_one(self):
        for n,k in ((7,51),(8,57),(8,141)):
            out=generate(n,k)
            j,w,H=n-2,out.seed,out.support
            m=k<<n
            B=m*m-1
            F=tower(j)[-1]
            L=matrix(F,[-w,1])
            self.assertEqual(gcd(B,determinant(L)),H)
            U=joint_projector(n,k)
            self.assertEqual(matmul(U,U,H),U)
            self.assertEqual(sum(U[i][i] for i in range(len(U)))%H,1)
            d=1<<j
            for i in range(d):
                # The swap kernel, on both signed components.
                self.assertTrue(all((m*a+b)%H==0 and (a+m*b)%H==0
                                    for a,b in zip(U[i],U[i+d])))
            # Contraction by X-w kills both halves of every projected column.
            for block in (U[:d],U[d:]):
                self.assertTrue(all(not any(row) for row in matmul(L,block,H)))
            with self.assertRaises(ValueError):
                projector(j,2,H)
        with self.assertRaises(ValueError):
            sign_projector(3,5)

    def test_all_small_inputs(self):
        ps=list(primes(65536))
        def trial(x):
            for p in ps:
                if p*p>x:
                    return True
                if x%p==0:
                    return False
            return True
        counts=Counter()
        for n in range(3,17):
            valid=sorted(ks(n,1<<n))
            self.assertEqual(valid,[k for k in range(1,1<<n,2) if admissible(n,k)])
            for k in valid:
                out=generate(n,k)
                expected=tuple(e for e in (-1,1) if trial((k<<n)+e))
                self.assertEqual(out.signs(),expected)
                counts[expected]+=1
                for e in (-1,1):
                    N=(k<<n)+e
                    self.assertEqual(jacobi(11,N),-1)
                    self.assertEqual(jacobi(7,N),-e)
                    self.assertEqual(verify(n,k,e,n-2,out.seed),e in expected)
        self.assertEqual(counts,Counter({():371,(1,):88,(-1,):83,(-1,1):25}))

    def test_fixed_seed(self):
        self.assertEqual(trace(9,9),345946302)
        self.assertEqual(constant(0),((73727,19218),))
        self.assertEqual(constant(1),((79164837199871,345946302),(79164837199873,345946302)))
        self.assertEqual(constant(2),())
        for t in (0,1,2,3,4,1000,4542661):
            self.assertTrue(admissible(30*t+13,9))
        for n,k in ((2,9),(42,9),(43,10),(43,1),(3,11)):
            with self.assertRaises(ValueError):
                generate(n,k)
        self.assertFalse(verify(43,9,1,1,0))
        self.assertFalse(verify(43,9,-1,41,345946303))

    def test_negative_lemma(self):
        self.assertEqual(check_negative_divisors(),(397,34403783,49,28))
        # m can be square in the second residue class. Its square-root factor
        # cannot be ignored by a proof that uses the short depth.
        n,k=148,9
        self.assertTrue(admissible(n,k))
        r=bound(n,4).r
        self.assertEqual(((k<<n)-1)%(isqrt(k<<n)-1),0)
        self.assertFalse(verify(n,k,-1,r-2,1))

    def test_certificates(self):
        rows=read('twin_witness.csv')
        self.assertEqual([list(row.values()) for row in rows],
                         [list(map(str,row)) for row in certificates()])
        self.assertEqual(len(rows),10)
        for row in rows:
            n,k,e,j=(int(row[t]) for t in ('n','k','sign','level'))
            z=int(row['root_hex'],16)
            self.assertTrue(verify(n,k,e,j,z))
            self.assertFalse(verify(n,k,e,j,z+1))
            self.assertFalse(verify(n,k,e,j-1,z))

    def test_sieve(self):
        got=sieve(256,25,1000)
        want=[k for k in sorted(ks(256,25*462)) if all(((k<<256)**2-1)%p for p in primes(1000))]
        self.assertEqual(got,want)
        for row in read('twin_search.csv'):
            n=int(row['n'])
            survivors=sieve(n)
            self.assertEqual(len(survivors),int(row['sieve_survivors']))
            pos=int(row['packed_tests'])
            if row['k']:
                self.assertEqual(survivors[pos-1],int(row['k']))
            else:
                self.assertEqual(pos,len(survivors))

    def test_native_vs_python(self):
        rows=read('twin_timing.csv')
        self.assertEqual(len(rows),90)
        cached={}
        for row in rows:
            n,k=(int(row[t]) for t in ('n','k'))
            if (n,k) not in cached:
                cached[n,k]=generate(n,k).signs()
            for e,col in [(-1,'minus'),(1,'plus')]:
                self.assertEqual(int(row[col]),int(e in cached[n,k]))
            self.assertTrue(min(int(row[t]) for t in ('packed_ns','separate_ns'))>0)

    def test_record(self):
        from record_twin import rows as report, screen, merge
        records=read('twin_record.csv')
        self.assertEqual(len(records),128)
        self.assertEqual(sum(bool(row['least_factor']) for row in records),111)
        self.assertEqual(records[1]['least_factor'],'266198243')
        self.assertEqual(records[0]['short_level'],'34074088')
        self.assertEqual(records[0]['status'],'unclassified')
        least={}
        for i,row in enumerate(records):
            if row['least_factor']:
                p=int(row['least_factor'])
                self.assertTrue(prime(p))
                self.assertEqual((9*pow(2,int(row['n']),p)+int(row['sign']))%p,0)
                if p<=1<<24:
                    least[i//2,int(row['sign'])]=p
        self.assertEqual([list(row.values()) for row in records],
                         [list(map(str,r)) for r in report(merge(least))])
        self.assertEqual(screen(limit=50000),{k:p for k,p in least.items() if p<=50000})
