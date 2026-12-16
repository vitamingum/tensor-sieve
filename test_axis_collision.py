"""Oracle checks for the single-coordinate Mersenne contraction."""
from fractions import Fraction
from math import comb, gcd, isqrt
from random import Random
import subprocess
import unittest
from axis_study import (RESULT, LARGE, NATIVE, exponents, read, run, validate)


def choose_slope(n, m, c, bound):
    # Integer Euclidean quotients, then evaluate the convergent backwards.
    x,y=n-c*c,m*c*c
    den,prev=0,1
    coeff=[]
    while y:
        a,r=divmod(x,y)
        if den*a+prev>bound:
            break
        coeff.append(a)
        den,prev=den*a+prev,den
        x,y=y,r
    u,v=1,0
    for a in reversed(coeff):
        u,v=a*u+v,u
    if v!=den:raise ArithmeticError
    return u,v


def length(n,m):
    lo,hi=0,1
    while m**3*hi**5<n:hi*=2
    while hi-lo>1:
        mid=(lo+hi)//2
        if m**3*mid**5<n:lo=mid
        else:hi=mid
    return hi


def check_strip(n,m,L,first,x):
    hmax=(isqrt(n)-1)//m
    radius=first//L
    h=min(first+radius,hmax)
    c=1+m*h
    a,b=choose_slope(n,m,c,radius//L)
    def f(t):
        return t*(b*Fraction((n-1)//m-t,1+m*t)-a)
    # Work directly in cofactor coordinates, independently of t0 in C++.
    fh=f(h)
    e=-(-fh.numerator//fh.denominator)+L-1
    fx=f(x)
    if not -2*L < fx-fh < L:
        raise ArithmeticError('strip lost its continuous bound')
    # Check the alternative expression used for the native polynomial root.
    r=(n+1)%(m*m)
    offset=b*(c*c+n-c*r)//(m*m*c)-L+1
    if e!=b*((n+1-r)//(m*m))-a*h-offset:
        raise ArithmeticError('exponents disagree')
    if fx.denominator==1 and not 0<=e-fx<3*L:
        raise ArithmeticError('collision outside the grid')
    return e,e-fx,a,b


class Axis(unittest.TestCase):
    def test_table(self):
        rows=read(RESULT)+read(LARGE)
        self.assertEqual(sorted(set(int(r['p']) for r in rows)),exponents(127))
        for r in rows:validate(r)
        self.assertEqual(sum(r['verdict']=='prime' for r in read(LARGE)),1)
        self.assertEqual(int(read(LARGE)[0]['cells']),40455880505586)

    def test_empty_and_complete_ranges(self):
        total=0
        for p in exponents(43):
            n,m=(1<<p)-1,2*p
            last=(isqrt(n)-1)//m
            L=length(n,m)
            visited=0
            for i in range(1,min(last,L*L)+1,3*L):
                for x in range(i,min(last+1,L*L+1,i+3*L)):
                    visited+=1
                    self.assertEqual(x,visited)
                    self.assertLess(x-i,3*L)
            first=L*L+1
            while first<=last:
                radius=first//L
                for x in range(first,min(first+2*radius,last)+1):
                    visited+=1
                    self.assertEqual(x,visited)
                    check_strip(n,m,L,first,x)
                first+=2*radius+1
            self.assertEqual(visited,last)
            total+=visited
        self.assertEqual(total,sum(1 for p in exponents(43)
                                   for q in range(2*p+1,1+isqrt((1<<p)-1),2*p)))

    def test_synthetic_pairs(self):
        # Put a true factor anywhere in its block. Cofactors need not be prime.
        rng=Random(512)
        for _ in range(5000):
            m=rng.randrange(2,400,2)
            k=rng.randrange(2,1<<rng.randrange(5,58))
            l=rng.choice((k,k+1,rng.randrange(k,3*k)))
            n=(1+m*k)*(1+m*l)
            L=length(n,m)
            if k<=L*L:continue
            first=max(L*L+1,k-rng.randrange(1+k//L))
            while first+2*(first//L)<k:first+=1
            e,j,a,b=check_strip(n,m,L,first,k)
            self.assertEqual(j.denominator,1)
            self.assertEqual(e-int(j),k*(b*l-a))
            # The full-hit quadratic must recover k exactly.
            t=(n-1)//m
            u=e-int(j)
            self.assertEqual((b+m*a)*k*k-(b*t-a-m*u)*k+u,0)

    def test_actual_cells(self):
        for p,q,want in [(67,193707721,571),(101,7432339208719,45509)]:
            n,m=(1<<p)-1,2*p
            L=length(n,m)
            k=(q-1)//m
            first=L*L+1
            while first+2*(first//L)<k:first+=2*(first//L)+1
            e,j,_,_=check_strip(n,m,L,first,k)
            self.assertEqual(j,want)
            beta=pow(3,m,n)
            self.assertEqual(gcd(pow(beta,e,n)-pow(beta,want,n),n),q)

    def test_low_order_count(self):
        primes=[2]+exponents(1000)
        for p in exponents(127):
            if p<23:continue
            n=(1<<p)-1
            s=(p-1)//primes[p-1].bit_length()
            self.assertLess(primes[p-1]**s,n)
            self.assertGreater(comb(p,s),6*p*length(n,2*p))

    @unittest.skipUnless(NATIVE.exists(),'run sh tools/build_axis.sh')
    def test_native(self):
        subprocess.run([NATIVE,'check'],check=True,capture_output=True)
        rows=run([(p,b) for p in exponents(43) if p>=11 for b in range(2,202)])
        self.assertEqual(len(rows),2000)
        for r in rows:validate(r)
        kinds={r['via'] for r in rows}
        self.assertTrue({'grid','unit','exact','tiny','spacing','base'}<=kinds)
        self.assertTrue(any(int(r['full'])>0 and r['verdict']=='prime' for r in rows))


if __name__=='__main__':unittest.main()
