"""Replays of the rank-two and rank-three formulas and certificate tests."""
import unittest
from collections import Counter
from decimal import Decimal,localcontext
from itertools import islice
from math import gcd
from endpoint_study import read
from pairing_check import xmul,check
from pairing_witness import Curve,generate,parameters
from split_orders import BASE,H,verify
import elliptic_tensor as et


def rows(name):
    return [{k:int(v) for k,v in r.items()} for r in read(name)]


def equal(P,Q,N):
    a,b=P
    c,d=Q
    return gcd(gcd(a,b),N)==gcd(gcd(c,d),N)==1 and (a*d-b*c)%N==0


class EllipticTensor(unittest.TestCase):
    def test_formulas(self):
        # Arbitrary projective differences, including over a composite ring.
        for N,i in [(17,4),(257,16),(65,8),(625,182)]:
            self.assertEqual(i*i%N,N-1)
            for a,b in [(3,1),(7,2),(2,3),(9,11)]:
                if gcd(a*b,N)!=1:continue
                for k in [1,2,3,4,5,8,9,15,17,20,43,64,100]:
                    r=et.ladder(k,(a,b),N)
                    s=et.ladder(k,(a,b),N,True)
                    for j in range(2):
                        self.assertTrue(equal(r[j],xmul(k+j,(a,b),N),N))
                        X,Z=s[j]
                        self.assertTrue(equal((i*X,Z),xmul(k+j,(i*a,b),N),N))
        with self.assertRaises(ValueError):et.ladder(4,(5,1),15)
        with self.assertRaises(ValueError):et.ladder(0,(3,1),17)

    def test_recovery_and_pairings(self):
        plus={(r['x'],r['h']):r['hit'] for r in rows('elliptic_controls')}
        for r in rows('pairing_certificates'):
            x,h,a=r['x'],r['h'],r['a']
            ps,N,m,F=parameters(x,h)
            self.assertEqual(et.generate(x,h,a),generate(x,h,a))
            self.assertTrue(et.check(x,h,a))
            self.assertTrue(et.check(x,h,r['u'],True))
            b=plus[x,h]
            d=b**3+b
            E=Curve(N,d,m)
            E.A=d*d
            S=(b*d,d*d,1)
            # Reference uses a complete Jacobian multiplication.
            P=E.mul(m//F,S)
            xy,W,ws=et.generate(x,h,b,True)
            self.assertEqual(E.affine(P),xy)
            self.assertEqual(E.pair(P,F),W)
            self.assertTrue(verify(x,h,ws))
            u=xy[0]*pow(d,-1,N)%N
            self.assertTrue(et.check(x,h,u,True,True))
            self.assertTrue(check(x,h,u*m,True))
            for p in ps:
                X,Z=et.ladder(p,(u,1),N,True)[0]
                if Z:self.assertFalse(et.check(x,h,X*pow(Z,-1,N),True,True))

    def test_controls(self):
        data=rows('elliptic_controls')
        self.assertEqual(len(data),512)
        self.assertEqual(sum(r['first_ok'] for r in data),38)
        for r,old in zip(data,rows('pairing_controls')):
            x,h=r['x'],r['h']
            self.assertEqual((x,h,r['prime']),(old['x'],old['h'],old['prime']))
            self.assertEqual(bool(r['hit']),bool(r['prime']))
            self.assertEqual(et.check(x,h,old['first']),old['first_ok'])
            self.assertEqual(r['first'],next(et.plus_seeds(x,h)))
            self.assertEqual(et.check(x,h,r['first'],plus=True),r['first_ok'])
            self.assertEqual(check(x,h,r['first']*x**(2*h),False),r['first_ok'])
            if r['prime']:
                self.assertTrue(et.check(x,h,r['hit'],plus=True))
        self.assertEqual([r['a'] for r in rows('elliptic_seeds')],list(islice(et.plus_seeds(BASE,H),8)))

    def test_native(self):
        data=rows('elliptic_layers')
        self.assertEqual(len(data),108)
        self.assertEqual(Counter((r['h'],r['method']) for r in data),
                         {(h,i):6 for h in (128,1024,8192) for i in range(6)})
        for h in (128,1024,8192):
            d=[r for r in data if r['h']==h]
            words=[]
            for method in range(6):
                values={r['check'] for r in d if r['method']==method}
                self.assertEqual(len(values),1)
                words.append(values.pop())
            self.assertEqual(words[0],words[1])
            self.assertEqual(words[3],words[4])
            self.assertEqual((BASE**(4*h)+1).bit_length(),d[0]['bits'])
        self.assertEqual(len(rows('elliptic_times')),60)

    def test_full_width(self):
        data=rows('elliptic_record')
        self.assertEqual([r['method'] for r in data],[6,4,3])
        with localcontext() as ctx:
            ctx.prec=70
            k=Decimal(BASE).ln()/Decimal(2).ln()*(2*H-1)
            top=int(Decimal(2)**(14+k-int(k)))
            self.assertEqual(int(k)+1,data[0]['k_bits'])
            self.assertEqual(int(str(data[0]['prefix']),2),top)
        for r in data:
            self.assertEqual(r['bits'],136696773)
            self.assertTrue(all(r[k]>136690000 for k in ['x_bits','z_bits','u_bits','v_bits']))
        for k in ['x','z','u','v']:
            self.assertEqual(data[1][k],data[2][k])
            # The C++ check compares the full residues. Independently
            # constrain the saved words including the small reduction carry.
            mod=1000000007
            residue=(pow(BASE,4*H,mod)+1)%mod
            scale=2 if (k in ('x','z'))==(top%2==0) else 4
            self.assertIn(data[1][k],{(scale*data[0][k]-j*residue)%mod for j in range(scale)})
