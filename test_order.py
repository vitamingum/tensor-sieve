"""Cross-check folded order transcripts and explicit failure cases."""
import csv
from fractions import Fraction
from pathlib import Path
import unittest
from unittest.mock import patch

from guarded_order import (Group,Plan,checkpoints,compact,verify_compact,verify_raw,
                           parse_compact,payload,indices,challenge,domain)
from order_study import CASES
from order_controls import rows,controls,hard_case,CONTROLS

ROOT=Path(__file__).resolve().parent


def read(name):
    with (ROOT/'results'/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


class GuardedOrder(unittest.TestCase):
    def test_fold_invariant(self):
        for n,k,r in CASES[:4]:
            p=Plan(r)
            g=Group(n,k)
            raw=checkpoints(g,p)
            self.assertTrue(g.direct())
            t=p.prefix(n)
            self.assertEqual(len(set(indices(0,t,r))),2**r-1)
            for c in (0,1,5,(1<<p.bits)-1):
                with patch('guarded_order.randbits',return_value=c):
                    self.assertTrue(verify_raw(g,p,raw))
            proof=compact(g,p,raw)
            self.assertTrue(verify_compact(g,p,proof))
            x,y=g.base,proof[0]
            prefix=domain(g,p,y)
            for i,mid in enumerate(proof[1:]):
                if t&1:
                    x=g.squares(x,1)
                t//=2
                self.assertEqual(g.squares(x,t),mid)
                prefix,c=challenge(prefix,g,p,i,mid)
                x=g.combine(x,c,mid)
                y=g.combine(mid,c,y)
                self.assertEqual(g.squares(x,t),y)

    def test_bad_inputs(self):
        for n,k,r in CASES[:2]:
            g,p=Group(n,k),Plan(r)
            raw=checkpoints(g,p)
            proof=compact(g,p,raw)
            for bad in (proof[:-1],proof+(g.one,), (g.one,)+proof[1:],
                        proof[:1]+(g.one,)+proof[2:],proof[:1]+((0,)*len(g.one),)+proof[2:],
                        proof[:1]+((g.N,)*len(g.one),)+proof[2:]):
                self.assertFalse(verify_compact(g,p,bad))
            for b in (payload(g,proof)[:-1],payload(g,proof)+b'x'):
                with self.assertRaises(ValueError):
                    parse_compact(g,p,b)
            self.assertFalse(verify_raw(g,p,raw[:-1]))
            self.assertFalse(verify_raw(g,p,(g.one,)+raw[1:]))
        for n,k in ((519,0),(618,7)):
            self.assertFalse(Group(n,k).direct())
            with self.assertRaises(ValueError):
                checkpoints(Group(n,k),Plan(2))
        for plan in (Plan(0),Plan(2,8),Plan(2,145),Plan(16)):
            with self.assertRaises(ValueError):
                plan.prefix(521)

    def test_real_composite_controls(self):
        self.assertEqual([list(map(str,x)) for x in controls()],
                         [list(r.values()) for r in read('order_false')])
        for h,b,d in CONTROLS:
            g,p,tree=hard_case(h,b,d)
            self.assertTrue(g.member(tree[0]))
            self.assertEqual(g.squares(tree[0],p.guard),g.minus)
            self.assertNotEqual(g.squares(g.base,p.prefix(g.n)),tree[0])
            self.assertFalse(verify_raw(g,p,(tree[0],)+((1+(b<<h),),)*(len(tree)-1)))

    def test_toy_adaptive_maximum(self):
        toy=list(rows())
        self.assertEqual([list(map(str,x)) for x in toy],
                         [list(r.values()) for r in read('order_toy')])
        for D,r,b,t,weak,strong,bound in toy:
            self.assertLessEqual(Fraction(strong),Fraction(bound))
            self.assertEqual(Fraction(strong),1-(1-Fraction(1,1<<b))**r)
        self.assertEqual(toy[-1][4:6],('3/4','31/256'))

    def test_archived(self):
        saved=read('order_proofs')
        times=read('order_time')
        self.assertEqual(len(times),3*len(CASES))
        self.assertEqual(len(saved),len(CASES))
        for (n,k,r),row in zip(CASES,saved):
            self.assertEqual([int(row[x]) for x in ('n','k','rounds','bits')],[n,k,r,144])
            p=Plan(r)
            g=Group(n,k)
            data=bytes.fromhex(row['compact_hex'])
            proof=parse_compact(g,p,data)
            self.assertTrue(all(map(g.member,proof)))
            group=[x for x in times if int(x['n'])==n and int(x['k'])==k]
            self.assertEqual([int(x['rep']) for x in group],[0,1,2])
            for d in group:
                self.assertEqual([int(d[x]) for x in ('guard','prefix','compact_bytes','raw_bytes')],
                                 [p.guard,p.prefix(g.n),len(data),g.size*(1<<r)])
            if n<=1804:
                self.assertTrue(verify_compact(g,p,proof))
                self.assertEqual(payload(g,compact(g,p,checkpoints(g,p))),data)

    @unittest.skipUnless((ROOT/'build/order_kernel.so').exists(),'optional native backend')
    def test_native(self):
        for n,k,r in CASES[:6]:
            p=Plan(r)
            g=Group(n,k,True)
            g2=Group(n,k)
            for b in [0,1,3,2**144-1]:
                x=g2.squares(g.base,17)
                self.assertEqual(g.combine(x,b,x),g2.combine(x,b,x))
            self.assertTrue(g.direct())
            raw=checkpoints(g,p)
            self.assertTrue(verify_raw(g,p,raw))
            self.assertTrue(verify_compact(g,p,compact(g,p,raw)))
        for h,b,d in CONTROLS:
            g,p,tree=hard_case(h,b,d)
            self.assertFalse(verify_compact(Group(g.n,g.k,True),p,compact(g,p,tree)))
