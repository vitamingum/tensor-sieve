"""Replay the scalar tests against independent tensor and integer arithmetic."""
import random
import unittest
from math import gcd
from endpoint_study import gate,read,B,M,dominance
from prime_rungs import path
from twin_tensor import trace,iterate
from weight_fields import verify


def reference_carry(x,n,k,goal):
    m,e=divmod(n,32)
    c=k<<e
    N=(k<<n)-1
    a=[(x>>(32*i))%B for i in range(m)]+[x>>(32*m)]
    folded=-c*goal
    for i,v in enumerate(a):
        for j,u in enumerate(a):
            folded+=v*u*(c*B**(i+j) if i+j<m else B**(i+j-m))
    assert (folded-c*(x*x-goal))%N==0
    return folded*pow(N,-1,M)%M


def mixed_reference(x,n,l):
    """Use arbitrary integers and a prefix sum instead of the four-diagonal formula."""
    d=1<<l
    places=[(1<<((n*i+d-1)//d))*3**((2*i+d-1)//d) for i in range(d+1)]
    terms=[]
    for i in range(d):
        radix=places[i+1]//places[i]
        x,r=divmod(x+radix//2,radix)
        terms.append(r-radix//2)
    for i in range(2*d):
        if x==0:
            break
        j=i%d
        radix=places[j+1]//places[j]
        x,r=divmod(terms[j]+x+radix//2,radix)
        terms[j]=r-radix//2
    assert not x
    v=[a*b for a,b in zip(terms,places)]
    acc=s=0
    for i in range(1,d):
        s+=v[d-i]
        acc+=v[i]*s
    assert acc%places[-1]==0
    return (2-sum(v)**2-acc//places[-1])%M


class Terminal(unittest.TestCase):
    def test_general_projection(self):
        rng=random.Random(673)
        for n in [43,63,64,65,128,191,192,256,343,489,1023]:
            for k in [1,9,95643,94680419535]:
                N=(k<<n)-1
                for x in [0,1,N-1,N//2,rng.randrange(N)]:
                    for y in [2, (x*x)%N]:
                        low,limit,maybe=gate(x,n,k,y)
                        self.assertEqual(low,reference_carry(x,n,k,y))
                        if x*x%N==y:
                            self.assertTrue(maybe)
        # A small carry residue is insufficient. Even the all-zero input passes.
        self.assertTrue(gate(0,343)[-1])
        self.assertEqual(iterate(0,2,(9<<343)-1),2)

    def test_prime_length(self):
        rows=read('cut_rungs')
        self.assertEqual(len(rows),768)
        positives=set()
        for r in rows:
            p,k=int(r['r']),int(r['k'])
            N,a,end=path(p,k)
            low,limit,maybe=gate(a[-1],p+2,k)
            self.assertEqual((low,limit,int(maybe),int(end==0)),
                             tuple(int(r[t]) for t in ('carry_mod','bound','pass','prime')))
            self.assertTrue(end==0 or gcd(end,N)==1)
            if end==0:
                self.assertTrue(maybe)
                positives.add((p,k))
        self.assertEqual(positives,{(int(r['r']),int(r['k'])) for r in read('rung_primes')})
        self.assertEqual(sum(int(r['pass']) for r in rows),24)

    def test_full_terminals(self):
        layout={n:l for n,l,*_ in verify()}
        rows=read('cut_full')
        self.assertEqual({int(r['n']) for r in rows},{343,5893,23647,35647,35653,83413,83415})
        for r in rows:
            n=int(r['n'])
            self.assertEqual(r['status'],'match')
            self.assertEqual(int(r['test_pass']),int(r['prime']))
            self.assertEqual(int(r['prime']),int(n not in (35653,83413)))
            if n<=5893:
                N=(9<<n)-1
                x=iterate(trace(9,9,N),n-4,N)
                self.assertEqual(gate(x,n)[0],int(r['low']))
                self.assertEqual(mixed_reference(x,n,layout[n]),int(r['test_low']))
                self.assertEqual((x*x-2)**2%N,2)

    def test_fourth(self):
        rows=read('cut_fourth')
        self.assertEqual(len(rows),35)
        real=[r for r in rows if int(r['terminal'])]
        self.assertEqual(len(real),7)
        self.assertEqual(sum(int(r['hit']) for r in real),5)
        for r in rows:
            self.assertEqual(r['status'],'match')
            self.assertEqual(int(r['pass']),int(int(r['distance'])<=int(r['limit'])))
            if r['hit']=='1':
                self.assertEqual((r['pass'],r['second_pass']),('1','1'))
        dense=[r for r in rows if r['n']=='136279843']
        self.assertEqual(sum(int(r['pass']) for r in dense),4)
        self.assertTrue(all(r['second_pass']=='0' for r in dense))

    def test_bench(self):
        dense=read('cut_bench')
        self.assertEqual(len(dense),18)
        for r in dense:
            self.assertEqual((r['hit'],r['status']),('0','match'))
            for k in ('mix','radix'):
                x,cap=int(r[k+'_low']),int(r[k+'_limit'])
                self.assertEqual(int(r[k+'_pass']),int(min(x,M-x)<=cap))
                self.assertGreater(min(x,M-x),cap)
        stress=read('cut_stress')
        self.assertEqual(sum(int(r['tests']) for r in stress),80)
        self.assertTrue(all(r['mixed_pass']=='14' and r['nonroots']=='40' for r in stress))

    def test_seed(self):
        d,a,hi=dominance()
        self.assertEqual(hi-a,345946302)
        self.assertEqual(d,1<<23)
        self.assertEqual((345946302+(3<<16))%(3<<17)-(3<<16),-a)


if __name__=='__main__':
    unittest.main()
