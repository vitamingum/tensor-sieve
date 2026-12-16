import csv
import unittest
from math import isqrt
from pathlib import Path

from short_trace import depth, generate, verify, expand, steps


class ShortTrace(unittest.TestCase):
    def test_concrete_certificate(self):
        witness=127323762311616017529673676600762
        self.assertEqual(depth(107),30)
        self.assertEqual(generate(107),witness)
        self.assertTrue(verify(107,witness))
        self.assertFalse(verify(107,witness+1))

    def test_bad_parameters(self):
        for p in (2,3,11,14,15,21,25,121,13.0):
            with self.assertRaises(ValueError):verify(p,4)
        for t in (-1,8191,None,True,4.0):
            self.assertFalse(verify(13,t))

    def test_depth_conditions(self):
        for p in range(13,3000,2):
            if any(p%d==0 for d in range(3,isqrt(p)+1,2)):continue
            h=depth(p)
            H=2**h
            d=2**(p-3*h)
            self.assertLessEqual(8*d,H)
            self.assertLessEqual(2*d**3,H**2)
            self.assertLess(4*d**4,(H-d)**3)
            self.assertNotEqual((p-3*h)%3,0)

    def test_too_short(self):
        self.assertEqual(steps(64,1,2047),0)
        self.assertEqual(2047,23*89)
        self.assertEqual(sum(steps(t,1,2047)==0 for t in range(2047)),4)
        self.assertFalse(any(steps(t,2,2047)==0 for t in range(2047)))

    def test_exact_number_of_traces(self):
        for p in (13,17):
            modulus=2**p-1
            count=sum(steps(t,depth(p)-2,modulus)==0 for t in range(modulus))
            self.assertEqual(count,2**(depth(p)-2))

    def test_literal_tensor(self):
        for p in (13,17,19,23,29,31,37):
            for t in (generate(p),4,0,7,2):
                top,distinct=expand(p,t)
                self.assertEqual(top==(2**p-2,0),verify(p,t))
                if verify(p,t):self.assertEqual(distinct,2**depth(p))

    def test_known_inputs(self):
        for p in (13,17,19,31,61,89,107,127,521,1279,2203,4423):
            self.assertTrue(verify(p,generate(p)))
        for p in (23,29,37,41,43,47,53,59,67,71,73,79,83,97,101,103):
            self.assertFalse(verify(p,generate(p)))

    def test_logged_audit(self):
        with Path('results/short_trace.csv').open() as f:rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),23)
        self.assertEqual(sum(int(r['allowed_divisor_candidates']) for r in rows),56350676)
        for r in rows:
            p=int(r['p'])
            self.assertEqual(int(r['generation_steps'])+int(r['verification_steps']),p-2)
            self.assertEqual(int(r['divisors_found']),0)
            self.assertEqual(int(r['accepted']),int(verify(p,int(r['trace']))))
        with Path('results/short_trace_boundary.csv').open() as f:rows=list(csv.DictReader(f))
        self.assertEqual([int(r['accepted']) for r in rows],[4,0,0])


if __name__=='__main__':unittest.main()
