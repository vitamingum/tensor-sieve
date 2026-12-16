import unittest
from collections import defaultdict
from math import gcd,isqrt,prod
import split_orders as so
from endpoint_study import read


def rows(name):
    return [{k:int(v) for k,v in r.items()} for r in read(name)]


class SplitOrders(unittest.TestCase):
    def test_classifications(self):
        cases=rows('split_controls')
        proofs=rows('split_proofs')
        self.assertEqual(len(cases),512)
        self.assertEqual(sum(r['prime'] for r in cases),46)
        self.assertEqual(sum(r['prime'] and r['lanes']==10 for r in cases),6)
        saved=defaultdict(dict)
        for r in proofs:
            x,h,p,e,a,w=(r[k] for k in ['x','h','p','e','base','w'])
            N=x**(4*h)+1
            self.assertTrue(all(p%j for j in range(2,isqrt(p)+1)))
            self.assertEqual(pow(a,N-1,N),1)
            self.assertEqual(gcd(pow(a,(N-1)//p,N)-1,N),1)
            self.assertEqual(pow(a,(N-1)//p**e,N),w)
            self.assertEqual(pow(w,p**e,N),1)
            self.assertEqual(gcd(pow(w,p**(e-1),N)-1,N),1)
            saved[x,h][p]=w
        for r in cases:
            x,h=r['x'],r['h']
            fs=so.factors(x)
            self.assertEqual(prod(p**a for p,a in fs.items()),x)
            N=x**(4*h)+1
            self.assertEqual(r['bits'],N.bit_length())
            if r['prime']:
                ws=saved[x,h]
                self.assertEqual(set(ws),set(fs))
                self.assertTrue(so.verify(x,h,ws))
                for p in ws:
                    self.assertFalse(so.verify(x,h,{**ws,p:1}))
                    self.assertFalse(so.verify(x,h,{j:w for j,w in ws.items() if j!=p}))
            else:
                a=r['fermat_failure']
                self.assertTrue(1<a<N)
                self.assertNotEqual(pow(a,N-1,N),1)
                ws={p:pow(a,(N-1)//p**e,N) for p,e in so.orders(x,h).items()}
                self.assertFalse(so.verify(x,h,ws))

    def test_divisors(self):
        ds=rows('split_divisors')
        self.assertEqual(ds,so.trial_divisors())
        self.assertEqual(sum(r['count'] for r in ds),3071938)
        self.assertEqual(sum(r['cube'] for r in ds),19)
        for x,h in [(1,4),(8,4),(6,3),(2,2),(6,0),(9,4)]:
            with self.assertRaises(ValueError):so.orders(x,h)
        for x in range(2,200,2):
            for h in [4,5,8]:
                if all(h*a%3==0 for a in so.factors(x).values()):continue
                F=prod(p**e for p,e in so.orders(x,h).items())
                self.assertEqual(F,x**h*prod(so.factors(x)))

    def test_record(self):
        self.assertEqual(so.digits(so.BASE),41149829)
        self.assertEqual(list(so.orders(so.BASE,so.H)),[2,3,5,7,11,13,17,19,23,29])
        qs=so.progression()
        self.assertEqual(len(qs),142214)
        self.assertTrue(all(pow(so.BASE,4*so.H,q)!=q-1 for q in qs))
        data=so.workload()
        self.assertEqual(data+so.workload(49<<27),rows('split_work'))
        self.assertEqual(max(r['mul_bound'] for r in data),5604409)
        self.assertEqual(sum(r['mul_bound'] for r in data),37496070)
