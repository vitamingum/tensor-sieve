"""Small independent algebra and certificate checks."""
from fractions import Fraction
from math import gcd, lcm
import unittest

from double import FACTORS, depth, iterate, verify_witness
from matrix_screen import probe, trace
from replay import candidate_orders, replay_one, verified_sample, stage
from score import prime, certified_factors, score_ratio, lucas_lehmer
from screen import BASE_EXP
from verify import rows


def determinant(matrix):
    a=[r[:] for r in matrix]
    d=1
    sign=1
    for k in range(len(a)-1):
        if not a[k][k]:
            j=next((j for j in range(k+1,len(a)) if a[j][k]),None)
            if j is None:
                return 0
            a[j],a[k]=a[k],a[j]
            sign=-sign
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                a[i][j],rem=divmod(a[i][j]*a[k][k]-a[i][k]*a[k][j],d)
                assert not rem
        d=a[k][k]
    return sign*a[-1][-1]


def linear_trace(a,n):
    y,z=2,a
    for _ in range(n):
        y,z=z,a*z-y
    return y


def factor(n):
    r,output=2,[]
    while r*r<=n:
        while n%r==0:
            output.append(r)
            n//=r
        r+=1
    return output+([n] if n>1 else [])


class SecondRound(unittest.TestCase):
    def test_block_det(self):
        for p in (3,5,7,11):
            for a in (3,4,7):
                # A^2 tensor I_p minus I_2 tensor cyclic shift
                b=[[a*a-1,-a],[a,-1]]
                m=[[b[i//p][j//p]*(i%p==j%p)-(i//p==j//p and i%p==(j+1)%p)
                    for j in range(2*p)] for i in range(2*p)]
                v=linear_trace(a,2*p)
                self.assertEqual(determinant(m),2-v)
                self.assertEqual(trace(a,2*p,2047),v%2047)

    def test_reduced_exponents(self):
        for p,q in ((11,23),(11,89),(23,47),(23,178481),(29,233),(37,223)):
            for b1,b2 in ((3,7),(5,13),(10,19)):
                e=2*p*lcm(*range(1,b1+1))
                tests=[e]+[e*r for r in range(2,b2+1) if prime(r)]
                linear,mat=replay_one(p,q,factor(q-1),factor(q+1),(b1,b2))
                for a,s in linear.items():
                    self.assertEqual(s,stage(tests,lambda j:pow(a,j,q)==1))
                for a,s in mat.items():
                    self.assertEqual(abs(s),stage(tests,lambda j:trace(a,j,q)==2))
                g=candidate_orders(p,factor(q-1),b1,b2,900)[0]
                self.assertEqual(g,gcd(900*e,q-1))

    def test_replayed_rare_hits(self):
        sample=list(verified_sample())
        self.assertEqual(len(sample),1000)
        # Independently build the big L modulo q^2-1 using a sieve.
        b=2_000_000
        sieve=bytearray(b'\x01')*(b+1)
        for i in range(2,1415):
            if sieve[i]:
                sieve[i*i::i]=bytes(1+(b-i*i)//i)
        powers=[]
        for i in range(2,b+1):
            if sieve[i]:
                j=i
                while j*i<=b:
                    j*=i
                powers.append(j)
        for p,plus,minus in [(148196519,1,91374977),(148451099,34277987,81171767),
                             (148729129,8588291,90339427)]:
            q=next(q for a,q,_,_ in sample if a==p and q>=2**78)
            e=2*p
            for r in powers:
                e=e*r%(q*q-1)
            self.assertEqual(pow(12,(q-1)//2,q),q-1)
            self.assertEqual(trace(4,e*plus,q),2)
            self.assertEqual((q-1)//gcd(e,q-1),minus)
            self.assertTrue(prime(minus) and pow(3,e,q)!=1 and pow(3,e*minus,q)==1)
            if plus!=1:
                self.assertTrue(prime(plus) and trace(4,e,q)!=2)

    def test_unknown_factor_probes(self):
        for r in rows('blind.csv'):
            if not int(r['trace4'] or 0):
                continue
            p=int(r['p'])
            q=int(r['trace4'])
            self.assertEqual(probe(p,(1<<p)-1),q)
            self.assertEqual(pow(12,(q-1)//2,q),1)
            x=pow(3,BASE_EXP*p,q)
            self.assertTrue(x!=1 and pow(x,900,q)==1)

    def test_blocked_digit_ring(self):
        for p,fs in certified_factors():
            N=(1<<p)-1
            for n in (2,4,8,16,32,64):
                if n>=p:
                    continue
                e=[(i*p+n-1)//n for i in range(n+1)]
                r=[n*e[i]-i*p for i in range(n)]
                self.assertEqual(sorted(r),list(range(n)))
                u=pow(2,pow(n,-1,p),N)
                self.assertEqual(pow(u,n,N),2)
                self.assertEqual([pow(u,k,N) for k in r],[1<<v for v in e[:-1]])
                self.assertEqual(score_ratio(fs,n)<Fraction(n,n-1),lucas_lehmer(p))
                for i in range(n):
                    self.assertEqual(r[i]+n*(e[i+1]-e[i]),p+r[(i+1)%n])
                    for j in range(n):
                        carry,slot=divmod(r[i]+r[j],n)
                        self.assertEqual(slot,r[(i+j)%n])
                        self.assertEqual(carry,e[i]+e[j]-e[(i+j)%n]-p*((i+j)//n))
                if n<=16:
                    m=[[(1<<(e[i+1]-e[i]))*(i==j)-(i==(j+1)%n)
                        for j in range(n)] for i in range(n)]
                    self.assertEqual(determinant(m),N)

    def test_nonsplit_extension(self):
        # u^8-2 over F_23 and F_23[i], i^2=-1
        def power(a,b,k):
            x,y=1,0
            for _ in range(k):
                x,y=(x*a-y*b)%23,(x*b+y*a)%23
            return x,y
        roots=[(a,b) for a in range(23) for b in range(23) if power(a,b,8)==(2,0)]
        self.assertEqual(len(roots),8)
        self.assertEqual(sum(b==0 for a,b in roots),2)
        self.assertEqual(sum(power(a,b,11)==(1,0) for a,b in roots),1)

    def test_trace_witness(self):
        for n in (13,17,19,31,61,89,107,127):
            k=depth(n)
            N=(1<<n)-1
            self.assertTrue(verify_witness(n,iterate(4,n-2-k,N)))
            self.assertFalse(verify_witness(n,4))
        self.assertTrue(verify_witness(31,1570086542))
        self.assertTrue(verify_witness(127,75767585679605360512739263520802144959))
        for n in (11,15,21):
            with self.assertRaises(ValueError):
                verify_witness(n,64)
        self.assertEqual(iterate(64,1,2047),0)
        self.assertEqual(sum(verify_witness(13,x) for x in range(8191)),4)
        for n,fs in certified_factors():
            if n>=13 and len(fs)>1:
                for q in fs:
                    self.assertNotIn(q%(1<<(depth(n)+2)),(1,(1<<(depth(n)+2))-1))

    def test_tower_det(self):
        # Multiplication by a-X in the quotient by f^k(X).
        f=[0,1]
        for k in range(1,5):
            g=[0]*(2*len(f)-1)
            for i,x in enumerate(f):
                for j,y in enumerate(f):
                    g[i+j]+=x*y
            g[0]-=2
            f=g
            d=len(g)-1
            for a in (0,1,4,13,64,3470):
                m=[[a*(i==j)-(i==j+1)+g[i]*(j==d-1) for j in range(d)] for i in range(d)]
                self.assertEqual(determinant(m)%8191,iterate(a,k,8191))

    def test_double_mersenne(self):
        for p,q in FACTORS.items():
            n=(1<<p)-1
            self.assertTrue(lucas_lehmer(p) and q.bit_length()<n and pow(2,n,q)==1)
        for p in range(5,100,2):
            self.assertEqual(pow(2,(1<<(p-1))-1,7),1)

    def test_elementary_fallback(self):
        for n,fs in certified_factors():
            if n<13:
                continue
            k=n//3-1
            N=(1<<n)-1
            a=iterate(4,n-2-k,N)
            self.assertEqual(iterate(a,k,N)==0,len(fs)==1)
            if len(fs)>1:
                X=1<<(k+2)
                self.assertTrue(all(q%X not in (1,X-1) for q in fs))


if __name__=='__main__':
    unittest.main()
