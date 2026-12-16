"""Check the actual scalar order without trusting the elliptic curve producer."""
from collections import Counter
from itertools import islice
from math import gcd
import unittest
from pairing_witness import Curve,parameters,generate,worker,point,seeds,symbol
from pairing_check import check,xmul
from split_orders import BASE,H,verify,small
from pairing_compare import lucas,shared
from endpoint_study import read
from study_twin import jacobi


def data(stem):
    return [{k:int(v) for k,v in row.items()} for row in read(stem)]


def affine_line(P,Q,T,N,d):
    # Affine Miller factors, with vertical denominators retained.
    a,b=P
    x,y=Q
    u,v=T
    if a==x and (b+y)%N==0:return None,(u-a)%N
    s=((3*x*x-d*d)*pow(2*y,-1,N) if P==Q else (b-y)*pow(a-x,-1,N))%N
    X=(s*s-a-x)%N
    Y=(s*(a-X)-b)%N
    f=(v-b-s*(u-a))*pow(u-X,-1,N)%N
    return (X,Y),f


def affine_miller(P,T,n,N,d):
    R=P
    f=1
    for bit in bin(n)[3:]:
        R,v=affine_line(R,R,T,N,d)
        f=f*f*v%N
        if bit=='1':
            R,v=affine_line(R,P,T,N,d)
            f=f*v%N
    if R is not None:raise ArithmeticError('torsion')
    return f


class Pairing(unittest.TestCase):
    def test_replay(self):
        certs=data('pairing_certificates')
        ws={(r['x'],r['h'],r['p']):r['w'] for r in data('pairing_workers')}
        self.assertEqual((len(certs),len(ws)),(46,159))
        for r in certs:
            x,h,a,u=(r[k] for k in ('x','h','a','u'))
            ps,N,m,F=parameters(x,h)
            self.assertEqual(r['F'],F)
            d=a**3-a
            (X,Y),W,parts=generate(x,h,a)
            self.assertEqual(W,r['W'])
            self.assertEqual(X,u*d%N)
            self.assertEqual((Y*Y-X**3+d*d*X)%N,0)
            self.assertEqual(pow(W,F,N),1)
            self.assertTrue(verify(x,h,parts))
            self.assertTrue(check(x,h,u))
            self.assertTrue(check(x,h,a,False))
            self.assertFalse(check(x,h,1))
            for p,e in ps.items():
                self.assertEqual(gcd(pow(W,F//p,N)-1,N),1)
                w=parts[p]
                self.assertEqual(w,ws[x,h,p])
                self.assertEqual(pow(w,p**e,N),1)
                self.assertEqual(gcd(pow(w,p**(e-1),N)-1,N),1)
                self.assertEqual(w,worker(x,h,a,p))
                # [p] removes at least one required power.
                A,B=xmul(p,(u,1),N)
                if B:self.assertFalse(check(x,h,A*pow(B,-1,N)%N))

    def test_affine_pair(self):
        for r in data('pairing_certificates'):
            x,h,a=(r[k] for k in ('x','h','a'))
            ps,N,m,F=parameters(x,h)
            if N.bit_length()>300:continue
            d,S=point(a)
            E=Curve(N,d,m)
            for k in [F]+[p**e for p,e in ps.items()]:
                P=E.affine(E.mul(m//k,S))
                Q=(-P[0]%N,m*P[1]%N)
                f=affine_miller(P,Q,k,N,d)
                g=affine_miller(Q,P,k,N,d)
                self.assertEqual((-1)**k*f*pow(g,-1,N)%N,pow(r['W'],F//k,N))

    def test_controls(self):
        rows=data('pairing_controls')
        self.assertEqual(len(rows),512)
        self.assertEqual(Counter(r['attempt'] for r in rows),{0:466,1:35,2:8,3:1,5:2})
        for r,ref in zip(rows,data('split_controls')):
            x,h=r['x'],r['h']
            self.assertEqual((x,h,r['prime']),(ref['x'],ref['h'],ref['prime']))
            self.assertEqual(bool(r['attempt']),r['prime'])
            a=r['first']
            self.assertEqual(a,next(seeds(x,h)))
            self.assertEqual(check(x,h,a,False),r['first_ok'])
            self.assertEqual(r['first_ok'],r['attempt']==1)
            self.assertEqual(jacobi(a,x**(4*h)+1),-1)
            self.assertEqual(jacobi(a**3-a,x**(4*h)+1),1)
            if not r['prime']:self.assertFalse(check(x,h,2))

    def test_three(self):
        rows=data('pairing_three')
        self.assertEqual(len(rows),513)
        self.assertEqual(Counter((r['prime'],r['attempt']) for r in rows),{(0,0):495,(1,1):15,(1,3):3})
        for r in rows:
            x,h,e=r['x'],r['h'],r['e']
            N=x**(4*h)+1
            self.assertEqual(list(islice(seeds(x,h,two=False),2)),[2,3])
            if not r['prime']:
                self.assertNotEqual(pow(r['failure'],N-1,N),1)
                continue
            self.assertEqual(small(x,h)[0]['prime'],1)
            self.assertEqual(r['w'],worker(x,h,r['a']))
            self.assertEqual(pow(r['w'],3**e,N),1)
            self.assertEqual(gcd(pow(r['w'],3**(e-1),N)-1,N),1)
            projections=[]
            m=x**(2*h)
            for a in [2,3]:
                d,S=point(a)
                E=Curve(N,d,m)
                U=E.affine(E.mul(m//3**e,S))
                projections.append(U and U[0]*pow(d,-1,N)%N)
                self.assertEqual(E.mul(m//3,S) is not None,r['attempt']==1)
            self.assertEqual(*projections)

    def test_record_and_timing(self):
        rows=data('pairing_record')
        self.assertEqual([r['a'] for r in rows],list(islice(seeds(BASE,H),8)))
        for r in rows:
            d,S=point(r['a'])
            self.assertEqual((d,S),(r['d'],(r['X'],r['Y'],1)))
            self.assertEqual(S[1]**2,S[0]**3-d*d*S[0])
            self.assertEqual((symbol(r['a'],BASE,H),symbol(d,BASE,H)),(-1,1))
        self.assertEqual(rows[0]['a'],82)
        with self.assertRaises(ValueError):generate(BASE,H,82)
        old=data('pairing_times')
        comp=data('pairing_compare')
        self.assertEqual((len(old),len(comp)),(42,48))
        for r in comp:
            if r['rep']:continue
            x,h,b=r['x'],r['h'],r['b']
            ps,N,m,F=parameters(x,h)
            self.assertTrue(lucas(N,ps,b))
            self.assertTrue(verify(x,h,shared(N,ps,F,b)))
