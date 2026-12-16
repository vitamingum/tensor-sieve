"""Independent checks of delayed carries, residue reconstruction and timing artifacts."""
import cmath
from hashlib import sha256
from math import prod
from random import Random
from subprocess import run
import unittest

from fusion_bounds import requirements,target_bound,recover,input_bound,volume_words
from fusion_study import read,signature
from weight_fields import verify,ROOT,OUT


class DelayedCarry(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.small=verify('deep_small')
        cls.large=verify('deep')
        cls.pairs=verify('weight_pair')

    def test_field_choice(self):
        for rows,length in [(self.small,1200),(self.large,1024),(self.pairs,24)]:
            self.assertEqual(len(rows),length)
            self.assertEqual(len(set(r[2] for r in rows)),length)
        self.assertEqual(target_bound(10),935)
        for j in range(1,11):
            cnt,bits=requirements(self.large,j)
            self.assertGreaterEqual(cnt,target_bound(j))
            self.assertLessEqual(bits,60*cnt)
        self.assertEqual(requirements(self.large,10),(1010,59978))

    def test_fixed_point_recovery(self):
        rng=Random(25)
        for count in (1,2,4,19,127,1010):
            ps=[row[2] for row in self.large[:count]]
            P=prod(ps)
            for c in (0,1,-1,P//4,-(P//4),rng.randrange(-(P//4),P//4)):
                self.assertEqual(recover([c%p for p in ps],ps),c)

    def test_deep_digest(self):
        for name,rows,depths in [('deep',self.large,[2,4,7,10]),('deep_small',self.small,list(range(1,11)))]:
            data=read(name+'_trials')
            self.assertEqual([int(r['depth']) for r in data],depths)
            for r in data:
                self.assertEqual(r['status'],'match')
                self.assertEqual(r['sha256_gmp_raw'],signature(int(r['n'])))
                self.assertEqual(requirements(rows,int(r['depth'])),(int(r['fields']),int(r['crt_bits'])))
                spent=sum(int(r[k+'_ns']) for k in ('prep','work','pack','merge','finish'))
                self.assertGreaterEqual(int(r['elapsed_ns']),spent)

    def test_small_replay(self):
        for j in (1,3,7,10):
            proc=run([ROOT/'build'/'deep_fusion',OUT/'deep_small_fields.csv',OUT/'weight_fields.csv',str(j)],
                     capture_output=True,check=True)
            self.assertEqual(sha256(proc.stdout).hexdigest(),signature(343))

    def test_separate_tensor(self):
        # Direct integer iteration, with no digit normalization, vs evaluation at N.
        n,l,p,w,t,_=self.small[0]
        d=1<<l
        b=[(1<<((i*n+d-1)//d))*3**((2*i+d-1)//d) for i in range(2*d)]
        scales=[b[i]*pow(t,-i,p)%p for i in range(d)]
        x=[(-1)**i*(b[i+1]//(2*b[i])-1) for i in range(d)]
        N=b[d]-1
        a=sum(b[i]*x[i] for i in range(d))%N
        y=[sum(x[i]*scales[i]*pow(w,i*j,p) for i in range(d))%p for j in range(d)]
        for _ in range(7):
            a=(a*a-2)%N
            z=[0]*d
            for i in range(d):
                for j in range(d):
                    z[(i+j)%d]+=x[i]*x[j]*(b[i]*b[j]//b[i+j])
            z[0]-=2
            x=z
            self.assertEqual(sum(b[i]*x[i] for i in range(d))%N,a)
            y=[(v*v-2)%p for v in y]
            for i in range(d):
                c=sum(y[j]*pow(w,-i*j,p) for j in range(d))*pow(d*scales[i],-1,p)%p
                self.assertEqual(c,x[i]%p)

    def test_fourth_guard(self):
        rng=Random(2)
        def ft(a):
            return [sum(x*cmath.exp(2j*cmath.pi*i*k/len(a)) for i,x in enumerate(a)) for k in range(len(a))]
        for m,K in ((4,4),(8,4),(16,8)):
            for _ in range(5):
                a=[rng.randrange(-100,100) for i in range(m*K)]
                x=ft(a)
                y=[ft([complex(a[K*j+h],a[K*j+h+1]) for j in range(m)]) for h in range(0,K,2)]
                cap=K/m*sum(sum(abs(v[t])**2 for v in y)**2 for t in range(m))
                self.assertLessEqual(sum(abs(v)**4 for v in x)/(m*K),cap*(1+1e-10))

    def test_pair_output(self):
        rows=read('pair_stress')
        self.assertEqual(len(rows),96)
        self.assertEqual(sum(r['unchecked']=='wrong' for r in rows),17)
        for r in rows:
            self.assertEqual(r['status'],'match')
            self.assertEqual(int(r['fallback']),int(float(r['ratio'])>=1))
            if r['unchecked']=='wrong':
                self.assertEqual(r['fallback'],'1')
        for name,count in [('seed',1),('record',6),('full',7),('dense',12)]:
            rows=read('pair_'+name)
            self.assertEqual(len(rows),count)
            for r in rows:
                self.assertEqual(r['status'],'match')
                self.assertEqual((int(r['steps'])-int(r['warm']))//2,int(r['fused'])+int(r['fallback']))
                if name=='full':
                    self.assertEqual(int(r['zero']),int(int(r['n']) in (343,5893,23647,35647,83415)))
        self.assertEqual(read('pair_seed')[0]['low64'],read('weight_cold')[0]['low64'])
        self.assertEqual([r['low64'] for r in read('pair_record')],
                         [r['low64'] for r in read('weight_record') if r['method']=='0'])

    def test_energy(self):
        rows=read('fusion_energy')
        self.assertEqual(list(range(129)),[int(r['step']) for r in rows])
        self.assertEqual([input_bound(int(rows[128-j]['coarse_sum']),2**22,j) for j in (2,4,7,10)],
                         [3,11,90,715])
        for r in rows[18:128:2]:
            self.assertEqual(input_bound(int(r['fine_sum']),2**23,2),2)
            # Both ambiguous centered representations are at the endpoints of every radix.
            self.assertLess(int(r['fine_sum']),2**23*(2**15-1)**2)
        self.assertEqual(volume_words(136279843,10),2323571375)


if __name__=='__main__':
    unittest.main()
