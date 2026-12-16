"""Independent checks for the random-access calculations."""
from itertools import islice
from math import gcd,lcm,prod
import unittest
from endpoint_study import read
from jump_study import (RECORD,J,E,jump,local_case,mask_parameters,norm,tensor_case)
from jump_screen import survivors
from twin_tensor import iterate,trace
from weight_fields import verify


def data(name):
    return [{k:int(v) for k,v in row.items()} for row in read(name)]


class Jump(unittest.TestCase):
    def test_replays(self):
        rows=data('jump_control')
        self.assertEqual(len(rows),6)
        for a in rows:
            n,k=a['n'],a['k']
            N=(k<<n)-1
            w=trace(k,9,N)
            G=gcd(N,trace(E,w,N)-2)
            self.assertEqual(G,a['modulus'])
            self.assertEqual(w%G,a['seed'])
            raw,correct=jump(w,a['rung'],E,G)
            self.assertEqual(correct,a['residue'])
            if n==253:
                self.assertEqual(G,643*1259**2)
                self.assertNotEqual(raw,correct)
            else:
                self.assertEqual(G,N)
                self.assertGreater(N,13)
                self.assertEqual(N%(13 if n==43 else 5),0)
        with self.assertRaises(ValueError):jump(4,80,3,7)

    def test_lifts(self):
        count=0
        for N in range(3,100,2):
            for w in range(3,22):
                for e in (3,6,12,24):
                    g=gcd(N,trace(e,w,N)-2)
                    if g==1:continue
                    a,b=jump(w,41,e,g)
                    self.assertEqual(b,iterate(w,41,g))
                    count+=a!=b
        self.assertGreater(count,0)

    def test_cohort(self):
        rows=data('jump_local')
        self.assertEqual(len(rows),768)
        for a in rows:
            self.assertEqual(local_case(a['n'],a['k'],a['small'],a['prime']),a)
        self.assertEqual(sum(a['g']>1 for a in rows),588)
        self.assertEqual(sum(a['naive']!=a['jump'] for a in rows),1)
        self.assertEqual(sum(a['g']>1 and not a['small'] for a in rows),16)

    def test_new_screen(self):
        rows=data('jump_screen')
        c=data('jump_compare')
        self.assertEqual([a['k'] for a in rows],list(islice(survivors(),512)))
        self.assertEqual(len(c),512)
        extra=[]
        for a,t in zip(rows,c):
            n,k=a['n'],a['k']
            self.assertEqual(n,4093)
            self.assertEqual((k,a['g'],a['pm1']),(t['k'],t['g'],t['pm1']))
            for d in [a['g'],a['pm1'],t['pk'],t['wide']]:
                if d!=1:
                    self.assertTrue(1<d<(k<<n)-1)
                    self.assertEqual(k*pow(2,n,d)%d,1)
            if a['g']!=1:
                g=a['g']
                self.assertEqual(jump(trace(k,9,g),J,E,g)[1],a['rung_mod_g'])
                if a['pm1']==1:extra.append(k)
        self.assertEqual(len(extra),15)
        self.assertEqual(extra,[a['k'] for a in data('jump_avoided')])
        self.assertEqual(sum(a['g']>1 for a in rows),42)
        self.assertEqual(sum(a['pm1']>1 for a in rows),45)

    def test_direct_screen(self):
        rows=data('jump_divisor')
        self.assertEqual(len(rows),5)
        for a in rows[:-1]:
            N=(9<<a['n'])-1
            x=trace((lcm(*range(1,129))>>7)<<32,a['seed'],N)
            self.assertEqual((x%2**64,x%1000000007,gcd(N,x-2)),(a['low'],a['mod1e9p7'],a['gcd']))
        b=data('jump_divisor_recheck')[0]
        for key in ('n','B','v','odd_bits','seed','low','mod1e9p7','gcd'):
            self.assertEqual(rows[-1][key],b[key])
        self.assertEqual((b['n'],b['B'],b['v'],b['gcd']),(RECORD,512,128,1))
        self.assertEqual((lcm(*range(1,513))>>9).bit_length(),b['odd_bits'])
        verify('weight_compact')
        verify('weight')

    def test_symmetric(self):
        from symmetric_jump import select,signs,fixture,linear_symbol
        from study_twin import jacobi
        self.assertEqual(select(RECORD),377)
        self.assertEqual(signs(RECORD,377),[(-1,1)]*5)
        rows=data('jump_symbols')
        self.assertEqual([(a['constant'],a['A_multiplier']) for a in rows],
                         [(9,0),(763,0),(-745,0),(9,377),(9,-377)])
        self.assertTrue(all((a['plus'],a['minus'])==(-1,1) for a in rows))
        for n in [13,43,73,343]:
            N=(9<<n)-1
            for d in range(-30,31):
                for c in [7,11]:
                    if gcd(c,d)==1:
                        self.assertEqual(linear_symbol(c,d,n),jacobi(c+3*d*2**((n+1)//2),N))
        rows=data('jump_symmetric')
        self.assertEqual(len(rows),18)
        self.assertEqual([a['n'] for a in rows if a['prime']],[13,43,343,5893])
        for a in rows:
            self.assertEqual(select(a['n']),a['d'])
            self.assertEqual(a['nullity'],8*a['prime'])
            if a['n']<=500:self.assertEqual(fixture(a['n']),a)
            else:
                N=(9<<a['n'])-1
                for x in [9-2*a['d'],9,9+2*a['d']]:
                    self.assertEqual(iterate(trace(9,x,N),a['n']-2,N),0)

    def test_tensor(self):
        self.assertEqual(mask_parameters(),(345946302,-346113858,1,1,34074090))
        rows=data('jump_rank')
        self.assertEqual((len(rows),sum(a['checks'] for a in rows)),(769,92947))
        self.assertEqual(sum(a['prime'] for a in rows),25)
        for a in rows:
            self.assertEqual(a['first'],a['n']-2 if a['prime'] else -1)
            if a['n']==343 or (a['n']==43 and a['prime']):
                self.assertEqual(a,tensor_case(*[a[k] for k in ('n','k','a','b','D','start')]))
        for p,d,root in [(17,8,2),(97,16,8)]:
            self.assertEqual(pow(root,d//2,p),p-1)
            for s in range(5):
                y=[(j*j+s*j+13)%p for j in range(d)]
                values=[sum(x*pow(root,i*j,p) for j,x in enumerate(y))%p for i in range(d)]
                self.assertEqual(norm(y,p),prod(values)%p)

    def test_spectral_jump(self):
        cases={row[2]:row for row in verify('weight_pair')}
        rows=data('random_rung')
        self.assertEqual(len(rows),40)
        for a in rows:
            n,l,p,omega,rho,_=cases[a['p']]
            j=a['rung']
            D=1<<l
            self.assertEqual((n,l),(a['n'],a['l']))
            self.assertEqual(a['index'],pow(2,j,(p*p-1)//2))
            self.assertEqual(a['a']+a['b'],a['seed'])
            self.assertEqual(a['zeros'],0)
            self.assertNotEqual(a['det'],0)
            if j==2:
                self.assertEqual(a['mean'],iterate(a['a'],j,p))
                self.assertEqual(a['carry'],iterate(a['seed'],j,p)*pow(9*pow(2,n,p)-1,-1,p)%p)
            if n>5893:continue
            vals=[]
            carry=0
            for i in range(D):
                t=pow(omega,i,p)*pow(rho,-1,p)%p
                v=iterate(a['a']+a['b']*t,j,p)
                vals.append(v)
                carry+=v*pow(pow(t,-1,p)-1,-1,p)
            self.assertEqual(a['det'],prod(vals)%p)
            self.assertEqual(a['mean'],sum(vals)*pow(D,-1,p)%p)
            self.assertEqual(a['carry'],carry*pow(D,-1,p)%p)


if __name__=='__main__':
    unittest.main()
