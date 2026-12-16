"""Recheck the split progression, divisors and cyclic Fourier data."""
import unittest

from fusion_study import read
from prime_rungs import R,COUNT,BOUND,parameters,order,min_support,path,fourier,screen
from proth_batch import primes
from score import prime
from twin_tensor import admissible


class PrimeRungs(unittest.TestCase):
    def test_order(self):
        self.assertTrue(prime(R))
        d=(R-1)//2
        self.assertEqual(d,16*5*851749)
        self.assertTrue(prime(851749))
        self.assertEqual(order(R,71),d)
        self.assertEqual(pow(71,d,R),1)
        for q in (2,5,851749):
            self.assertNotEqual(pow(71,d//q,R),1)
        s=min_support(R)
        self.assertEqual(s,16508)
        self.assertTrue((s-1)*(s+2)<2*(R-1)<=s*(s+3))
        self.assertEqual(4*pow(2,R,R)*9%R-1,71)

    def test_sieve(self):
        start,step=parameters(R)
        rows=read('rung_screen')
        self.assertEqual(len(rows),COUNT)
        possible=set(primes(BOUND))
        self.assertEqual(sum(row['factor']=='0' for row in rows),10209)
        for i,row in enumerate(rows):
            k=int(row['k'])
            self.assertEqual((int(row['index']),k),(i,start+step*i))
            self.assertEqual((4*k-1)%R,0)
            self.assertEqual(k%462,9)
            q=int(row['factor'])
            if q:
                self.assertIn(q,possible)
                self.assertEqual(k*pow(2,R+2,q)%q,1)
        first=next(int(row['k']) for row in rows if row['factor']=='0')
        self.assertEqual(first,94680419535)
        self.assertTrue(all(first*pow(2,R+2,p)%p!=1 for p in possible))
        for i,k,q in screen(41,64,37):
            self.assertEqual(q,next((p for p in primes(37) if ((k<<43)-1)%p==0),0))

    def test_examples(self):
        rows=read('rung_primes')
        self.assertEqual(len(rows),24)
        for row in rows:
            r,k,w=(int(row[t]) for t in ('r','k','root'))
            self.assertTrue(prime(r) and admissible(r+2,k))
            N,a,end=path(r,k)
            self.assertEqual((N,a[0],end),(int(row['prime']),int(row['seed']),0))
            self.assertEqual(N%r,1)
            self.assertTrue(1<w<N and pow(w,r,N)==1)
            self.assertEqual(int(row['rank']),r)
            self.assertTrue(all(fourier(a,w,N)))
            self.assertEqual(int(row['lower_bound']),min_support(r))
        r=41
        self.assertEqual(path(r,9)[-1],0)
        self.assertNotEqual(path(r,9)[1][0],0)


if __name__=='__main__':
    unittest.main()
