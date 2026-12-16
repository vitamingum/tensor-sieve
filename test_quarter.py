"""Direct divisor checks, exceptions, positive witnesses and timing invariants."""
from fractions import Fraction
from math import gcd,isqrt,prod

import unittest

from proth_batch import N_EXP,COUNT
from quarter_proth import (bound, sufficient, cube_case, cube_root, shared_input,
                           classify, joint_ratio, ceil_log2, scalar)
from study_quarter import (ROOT, fixtures, remaining, read_rows, replay)


class Descent(unittest.TestCase):
    def test_direct_divisors(self):
        # All odd k in this box, even those in other residue classes modulo six.
        cases=exceptions=trials=0
        for n in range(24,85):
            for k in range(1,32,2):
                bits=k.bit_length()
                rs=[r for r in range(1,n//3+1) if sufficient(n,bits,r)]
                if not rs:
                    with self.assertRaises(ValueError):
                        bound(n,bits)
                    continue
                r=bound(n,bits).r
                self.assertEqual(r,rs[0])
                t=(k<<n)+1
                divisors=range((1<<r)+1,isqrt(t)+1,1<<r)
                trials+=len(divisors)
                hits=[q for q in divisors if t%q==0]
                expected=[1+(cube_root(k)<<(n//3))] if cube_case(n,k) else []
                self.assertEqual(hits,expected,(n,k))
                cases+=1
                exceptions+=bool(hits)
        self.assertGreater(cases,300)
        self.assertGreater(exceptions,20)
        self.assertGreater(trials,1000000)

    def test_cube_regression(self):
        n=24
        r=bound(n,1).r
        self.assertEqual(r,8)
        t=(1<<n)+1
        self.assertEqual(gcd(pow(3,1<<(r-1),t)+1,t),257)
        with self.assertRaises(ValueError):
            classify(n,[1],r,3)
        for j in range(1,128):
            self.assertEqual(cube_root(j**3),j)
            self.assertEqual(cube_root(j**3-1),j-1)

    def test_recurrence(self):
        # U_j(L) = L U_(j-1) - U_(j-2), split into its even and odd polynomials.
        for k in (1,3,5,7,19):
            for w in (1,2,7,8):
                z=Fraction((1<<14)*w*w,k)
                R,P=Fraction(1),Fraction(1)
                for i in range(1,31):
                    R=z*P-R
                    P=R-P
                    self.assertGreaterEqual(R,(z-3)**i)
                    self.assertGreaterEqual(P,(z-3)**i)
                    self.assertEqual(R.numerator%2,1)
                    self.assertEqual(P.numerator&-P.numerator,(i+1)&-(i+1))

    def test_record_parameters(self):
        b=bound(N_EXP,(6*COUNT+1).bit_length())
        self.assertEqual((b.r,b.M,b.L,b.J),(34079863,39610,19792,1722))
        self.assertFalse(sufficient(N_EXP,23,b.r-1))
        self.assertTrue(b.L*b.J>=b.r and b.M>=b.J*23+3)
        left,extra=remaining()
        self.assertEqual(len(left)-len(extra),127195)
        recorded=read_rows(ROOT/'results/proth_extra.csv')
        self.assertEqual({int(d['i']):(d['reason'],int(d['factor_or_cube_root'])) for d in recorded},extra)
        for i,(why,x) in extra.items():
            k=6*i+1
            if why=='shared':
                self.assertEqual((pow(2,N_EXP,x)*k+1)%x,0)
            else:
                self.assertEqual(x**3,k)
                self.assertEqual(N_EXP%3,0)


class Shared(unittest.TestCase):
    def test_shared_decisions_and_loss(self):
        n,r,ks=next((n,r,ks) for n,r,ks in fixtures() if n==192 and len(ks)==32)
        a=shared_input(n,ks,r)
        hits,G,H=classify(n,ks,r,a)
        self.assertEqual(hits,(133,211,721))
        self.assertEqual(G,prod((k<<n)+1 for k in hits))
        self.assertEqual(H%G,0)
        self.assertEqual(ceil_log2(joint_ratio(n,ks,r,a)),3)
        self.assertEqual(joint_ratio(n,ks,r,0),1)
        self.assertEqual(classify(n,ks,r,0)[0],())
        # Moduli need not be pairwise coprime.
        ks=[k for k in range(7,240,6) if not cube_case(n,k)]
        self.assertLess(len(set(((k<<n)+1)%5 for k in ks)),len(ks))
        self.assertGreater(sum(((k<<n)+1)%5==0 for k in ks),1)
        self.assertEqual(classify(n,ks,r,shared_input(n,ks,r))[0],tuple(k for k in ks if scalar(n,k)))
        for bad in ([7,7],[2],[1],[]):
            with self.assertRaises(ValueError):
                classify(n,bad,r,a)

    def test_archived_witnesses(self):
        from contextlib import redirect_stdout
        import io
        with redirect_stdout(io.StringIO()):
            replay(ROOT/'results',full=False)

    def test_reduction(self):
        rows=read_rows(ROOT/'results/proth_redc.csv')
        self.assertEqual(len(rows),72)
        cases={(int(x['n']),int(x['k'])) for x in rows}
        self.assertEqual(len(cases),12)
        for n,k in cases:
            t=(k<<n)+1
            v=pow(3,(t-1)//2,t)
            group=[x for x in rows if int(x['n'])==n and int(x['k'])==k]
            self.assertEqual(len(group),6)
            for row in group:
                self.assertEqual(v%(1<<64),int(row['low64']))
                self.assertEqual(int(v==t-1),int(row['prime']))
        scale=read_rows(ROOT/'results/proth_scale.csv')
        self.assertEqual(len(scale),3)
        self.assertEqual({x['low64'] for x in scale},{'8534123045654385820'})
        self.assertEqual((7*pow(2,N_EXP,1451)+1)%1451,0)
