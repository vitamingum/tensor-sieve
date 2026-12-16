"""Independent checks of integral rows, common missing columns and controls."""
from collections import Counter
from fractions import Fraction
from math import gcd,isqrt,prod
from random import Random
import unittest

from axis_study import NATIVE,exponents,read
from stride_study import BIG,GRID_WHEEL,RESULT,TIMES,run,verify
from test_axis_collision import choose_slope


def parameters(n,m,d,density):
    L=1
    while d*m**3*L**5<n:L*=2
    lo=L//2
    while L-lo>1:
        mid=(lo+L)//2
        if d*m**3*mid**5<n:lo=mid
        else:L=mid
    H=(L*density+99)//100
    V=L if H==L else isqrt((n-1)//(d*m**3*H**3))+1
    return H,V


def true_cell(n,p,k,first,density,period):
    m=2*p
    d=12
    w=4 if p%3==1 else 8
    T=(n-1)//m
    H,V=parameters(n,m,d,density)
    q=1+m*k
    l=(n//q-1)//m
    if n!=q*(1+m*l):raise ValueError('bad factor')
    mods=[r for r in (5,7,11,13) if period%r==0]
    if prod(mods)!=period or gcd(period,n)>1:raise ValueError('invalid extra modulus')
    if k<=H*V:
        r=(k-1)%d+1
        i=r+(k-r)//(3*V*d)*(3*V*d)
        j=(k-i)//d
        offset=((1+m*i)*pow(m*d,-1,period))%period
        assert (1+m*r)%8 in [1,7] and (1+m*r)%3!=0
        assert i+d*j==k
        result=(-i+d*offset,j+offset)
    else:
        J=first//H
        h=min(first+J,(isqrt(n)-1)//m)
        c=1+m*h
        A,B=choose_slope(n+m*w*c*c,m*d,c,J//V)
        a=d*A-w*B
        f=k*(B*l-a)
        assert f%d==0
        f//=d
        center=h*(B*Fraction(T-h,c)-a)/d
        E=-(-center.numerator//center.denominator)+V-1
        j=E-f
        # Find the missing value by enumerating all local pairs, with
        # no modular inverses and no call to the native hole constructor.
        off=0
        for r in mods:
            possible={x*(B*y-a)*pow(d,-1,r)%r for x in range(r) for y in range(r)
                      if (x+y+m*x*y-T)%r==0}
            hole=min(set(range(r))-possible)
            off+=(hole-E)*(period//r)*pow(period//r,-1,r)
        off%=period
        result=(d*(E+off),j+off)
    assert 0<=j<3*V and 0<=result[1]<3*V+period-1
    assert gcd(result[1],period)==1
    assert (result[0]-d*result[1])%k==0
    return result


class Stride(unittest.TestCase):
    def test_saved(self):
        rows=read(RESULT)+read(BIG)
        self.assertEqual([int(r['p']) for r in rows],exponents(127))
        for row in rows+read(TIMES)+read(GRID_WHEEL):verify(row)
        grid=read(TIMES)
        self.assertEqual(Counter(r['method'] for r in grid),
                         dict(original=8,stride=8,wide=8,wheel=8))
        for p in [89,107]:
            for trial in range(1,4):
                sample={r['method']:r for r in grid if int(r['p'])==p and int(r['trial'])==trial}
                self.assertEqual(sample['wide']['blocks'],sample['wheel']['blocks'])
                self.assertLess(int(sample['wheel']['retained']),int(sample['wide']['width']))

    def test_local_stride(self):
        # All compatible residues, including cases never realized by a
        # genuine divisor. The two branches must cover every one.
        for p in exponents(127):
            if p<11:continue
            m=2*p
            n=(1<<p)-1
            w=4 if p%3==1 else 8
            for r in (8,9,5,7,11,13,p):
                T=(n-1)//m
                pairs=[(k,l) for k in range(r) for l in range(r)
                       if (k+l+m*k*l-T)%r==0 and
                       (r!=8 or all((1+m*x)%8 in (1,7) for x in (k,l)))]
                possible=[u for u in range(r) if all(k*(l+u)%r==0 for k,l in pairs)]
                self.assertFalse(possible,(p,r,possible))
                if r in (8,9):
                    step=4 if r==8 else 3
                    self.assertTrue(all(k*(l+w)%step==0 for k,l in pairs))

    def test_large_synthetic(self):
        rng=Random(9801)
        tested=0
        for _ in range(4000):
            p=rng.choice([17,23,31,61,67,89,107,127])
            m=2*p
            s,t=rng.choice([(1,7),(7,1)])
            b=rng.choice((1,2))
            def pick(s):
                return next(x for x in range(12) if (1+m*x)%8==s and (1+m*x)%3==b)
            k=rng.randrange(1,1<<rng.randrange(3,48))*12+pick(s)
            l=rng.randrange(k//12+1,2*k+5)*12+pick(t)
            n=(1+m*k)*(1+m*l)
            density=rng.choice([25,50,100,150])
            H,V=parameters(n,m,12,density)
            first=max(H*V+1,k-rng.randrange(1+k//H))
            while first+2*(first//H)<k:first+=1
            period=prod(r for r in (5,7,11,13) if n%r)
            true_cell(n,p,k,first,density,period)
            tested+=1
        self.assertEqual(tested,4000)

    def test_real_factors(self):
        for p,q in [(41,13367),(59,179951),(67,193707721),(101,7432339208719),
                    (103,2550183799),(109,745988807)]:
            n=(1<<p)-1
            m=2*p
            k=(q-1)//m
            H,V=parameters(n,m,12,50)
            first=H*V+1
            while first+2*(first//H)<k:first+=2*(first//H)+1
            for period in (1,35,385,5005):
                exponent,j=true_cell(n,p,k,first,50,period)
                a=pow(3,m,n)
                self.assertEqual((pow(a,exponent,n)-pow(a,12*j,n))%q,0)

    @unittest.skipUnless(NATIVE.exists(),'run sh tools/build_axis.sh')
    def test_native(self):
        cases=[(p,b,d,density) for p in exponents(47) if p>=11
               for b in range(2,60) for d in (1,3,4,12) for density in (25,50,100,160)]
        self.assertEqual(len(cases),10208)
        for r in run(cases,False):verify(r)
        cases=[(p,b,12,50,P) for p in exponents(47) if p>=17
               for b in [2,3,7,17,127,255] for P in [1,5,7,11,13,35,385,5005]]
        rows=run(cases)
        for r in rows:verify(r)
        self.assertTrue(any(int(r['fallback']) for r in rows))
        self.assertTrue(any(int(r['full']) for r in rows))


if __name__=='__main__':unittest.main()
