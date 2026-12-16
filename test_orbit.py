"""Tests for endpoint compression, the algebraic obstruction and both screens."""
import csv
import unittest
from math import gcd
from pathlib import Path

from orbit_audit import audit,data,read,reference
from proth_batch import primes
from tail_projection import (RECORD,SEED,capacity,coefficient_ratio,compress,decision,
                             endpoint,excludes,height,lift_check)
from twin_tensor import iterate
from study_twin import independent

class ProjectionLimits(unittest.TestCase):
    def test_endpoints(self):
        rows=read('tail_controls.csv')
        self.assertEqual(len(rows),100)
        self.assertEqual([(int(r['n']),int(r['sign_or_zero'])) for r in rows
                          if int(r['sign_or_zero'])],[(13,1),(43,-1),(343,-1)])
        for i,r in enumerate(rows):
            n=13+30*i
            self.assertEqual(n,int(r['n']))
            a=endpoint(n)
            N=(9<<n)-1
            self.assertEqual(a*a,2*(N+1))
            if i<17 or i%15==0:
                y=iterate(SEED,n-3,N)
                self.assertEqual(int(r['low64']),y%(1<<64))
                self.assertEqual(int(r['sign_or_zero']),1 if y==a else -1 if y==N-a else 0)
                self.assertEqual(decision(n),decision(n,False))
                self.assertEqual(decision(n),independent(n,9,-1)[1])
        for n in (1,12,14,28,42):
            with self.assertRaises(ValueError):
                endpoint(n)
        with self.assertRaises(ValueError):
            decision(RECORD)

    def test_trace_coefficient(self):
        for n in (13,43,343):
            N=(9<<n)-1
            for j in range(2,7):
                u=iterate(SEED,n-2-j,N)
                for w in (u,(-u)%N):
                    c=coefficient_ratio(j,w,N)
                    self.assertEqual(c,iterate(w,j-2,N))
                    self.assertEqual(iterate(c,2,N),0)
        # Same identity over a two-prime product with different roots per sign.
        m=9<<43
        H=m*m-1
        u=iterate(SEED,35,H)
        self.assertEqual(coefficient_ratio(6,u,H),iterate(u,4,H))

    def test_lift(self):
        for n,es,signs,k in ((133,[19],[1],7),(343,[49,98],[1,-1],7),
                             (553,[79,158,237],[1,-1,1],7),(133,[67],[1],2),
                             (343,[172,34],[1,1],4),(313,[156,157],[1,-1],2)):
            v,bits=lift_check(n,es,signs,k)
            self.assertLessEqual(abs(v),1<<bits)
            if bits<n:
                self.assertLess(abs(v),9*(1<<n)-1)
            self.assertNotEqual(v,0)
        self.assertEqual(gcd(7,133),7)
        self.assertEqual(capacity(RECORD),7)
        self.assertEqual(capacity(RECORD,1,1<<64),6)
        self.assertEqual(capacity(RECORD,2),5)
        self.assertFalse(excludes(RECORD,8,1,8))
        for n in (133,163,313,343,553):
            for e in range(n):
                k,ms=compress(n,[e],1,1)
                self.assertLess((height(1)+13)*k+4*abs(k*e-n*ms[0]),n)
        with self.assertRaises(ValueError):
            excludes(100,1,1,1)

    def test_deeper_screen(self):
        rs=read('tail_sieve.csv')
        self.assertEqual([int(x['low']) for x in rs],[1<<j for j in range(2,35)])
        self.assertEqual([int(x['high']) for x in rs],[1<<j for j in range(3,36)])
        self.assertTrue(all(int(x['least_factor'])==0 for x in rs))
        self.assertEqual(sum(int(x['primes']) for x in rs),1480206277)
        self.assertEqual(sum(int(x['eligible']) for x in rs),740101847)
        # Independent verification of the initial counts, signs and residue test.
        ps=[p for p in primes(1<<20) if p>3]
        self.assertEqual(len(ps),sum(int(x['primes']) for x in rs[:18]))
        self.assertEqual(sum(p%8 in (1,7) for p in ps),
                         sum(int(x['eligible']) for x in rs[:18]))
        self.assertTrue(all(9*pow(2,RECORD,p)%p!=1 for p in ps))

    def test_baby_giant(self):
        self.assertEqual(audit('small')[:3],(50968,51464,2240))
        self.assertEqual(audit('full')[:3],(54556,54920,1280))
        small,big=data('small'),data('full')
        self.assertEqual(small,[[p if p<1<<18 else 0 for p in pair] for pair in big])
        ref,_,_=reference(1000)
        self.assertEqual(ref,[[p if p<1000 else 0 for p in pair] for pair in big])
        old=read('twin_deep.csv')
        for i,row in enumerate(old):
            want=[int(row[k]) for k in ('minus','plus')]
            self.assertEqual(big[i],[p if p<1<<24 else 0 for p in want])
