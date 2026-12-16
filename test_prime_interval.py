from math import gcd,prod
import unittest
from prime_interval import Center,Window,advance,search


class TestInterval(unittest.TestCase):
    def test_prefix_signal(self):
        cases={k:Center.family(k).evaluate() for k in range(1,33)}
        for a in range(1,17):
            w=Window(a,2*a-1)
            product=1
            for m in range(a,2*a):
                product*=prod(cases[m])
                self.assertEqual(w.prefix(m),product,(a,m))
            k=next((i for i in range(a,2*a) if cases[i]),None)
            got=w.first()
            self.assertEqual((got.k,got.primes),(k,cases.get(k,())))
            self.assertLessEqual(len(got.probes),a.bit_length())

    def test_both_composite_midpoint(self):
        w=Window(8,15)
        answer=w.first()
        self.assertEqual(Center.family(12).evaluate(),())
        self.assertEqual([(p.through,p.hit) for p in answer.probes],[(12,True),(10,True),(9,False)])
        self.assertEqual(answer.primes,(83010348331692982271,83010348331692982273))
        self.assertEqual(answer.steps,95)
        self.assertEqual(w.base,1236685043)
        self.assertEqual(w.prefix(9),1)
        self.assertEqual(w.prefix(15),prod(answer.primes)*21760664753063325144711169)

    def test_absorbing_gcd(self):
        w=Window(8,15)
        x=w.state
        previous=w.base
        hit_steps=[]
        for i in range(51,94):
            x=advance(x,1,w.modulus)
            g=gcd(x-2,w.modulus)
            self.assertEqual(g%previous,0)
            if g>previous:hit_steps.append(i)
            previous=g
        self.assertEqual(hit_steps,[63,81])

    def test_extra_windows_and_absence(self):
        self.assertEqual(search(1,15),(2,(294911,)))
        self.assertEqual(search(6,9),(None,()))
        self.assertEqual(search(11,15),(13,Center.family(13).evaluate()))
        self.assertEqual(search(17,25),(None,()))
        self.assertEqual(search(52,55),(None,()))

    def test_projection_paths(self):
        from interval_projection import path, bits, FIRST, SECOND
        for a in range(1,11):
            w=Window(a,2*a-1)
            actual=w.first()
            start,extra,count=path(list(range(a,2*a)),actual.k)
            self.assertEqual((start+extra,count),(actual.steps,len(actual.probes)))
        raw=list(range(22833364,22833396))
        self.assertEqual(path(raw),(137000186,187,5))
        self.assertEqual(bits(raw*2),8768018123)
        self.assertEqual(bits([FIRST,SECOND]*2),548003497)
        self.assertEqual(path([FIRST,SECOND],FIRST),(137000690,362,2))

    def test_sparse_products(self):
        from prime_interval import height
        for a in range(1,12):
            numbers=[(k,Center.family(k).t()+s) for k in range(a,2*a) for s in (-1,1)]
            for cycle in (2,3,5):
                selected=[pair for i,pair in enumerate(numbers) if i%cycle]
                mod=prod(n for k,n in selected)
                x=advance(Center.family(a).seed(mod),height(a)-1,mod)
                base=gcd(x-2,mod)
                for k in range(a,2*a):
                    x=advance(x,1 if k==a else 6,mod)
                    expected=prod(n for j,n in selected if j<=k and n in Center.family(j).evaluate())
                    self.assertEqual(gcd(x-2,mod),base*expected)

    def test_bounds(self):
        for a,b in [(0,7),(1,2),(4,8),(4,3),(True,1)]:
            with self.assertRaises(ValueError):Window(a,b)
        for m in (6,12):
            with self.assertRaises(ValueError):Window(7,11).prefix(m)


if __name__=='__main__':unittest.main()
