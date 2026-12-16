"""Direct tests of the bisection, projection and collision examples."""
import unittest
from collections import Counter
from math import gcd
from endpoint_study import gate,read,M
from twin_tensor import iterate,trace
from test_endpoint import mixed_reference
from rung_search import RECORD,experiment,first_true
from quarter_proth import bound,sufficient


class RungSearch(unittest.TestCase):
    def test_search(self):
        data=[{k:int(v) for k,v in a.items()} for a in read('rung_bisection')]
        self.assertEqual(len(data),768)
        self.assertEqual([(a['r'],a['k']) for a in data],[(int(b['r']),int(b['k'])) for b in read('cut_rungs')])
        for a in data:
            self.assertEqual(a,experiment(a['r'],a['k']))
            if 0<=a['first']<a['r']+2:
                N=(a['k']<<(a['r']+2))-1
                self.assertTrue(1<a['factor']<N and N%a['factor']==0 and 1<a['at6']<N)
                self.assertGreater(a['small'],1)
            elif a['prime']:
                self.assertEqual(a['first'],a['r']+2)
                self.assertTrue(a['early_failure'])
            else:
                self.assertEqual(a['first'],-1)
        self.assertEqual(Counter(a['first'] for a in data if a['prime']==0),
                         {-1:424,0:176,1:12,2:52,3:19,4:42,5:17,6:2})
        self.assertEqual(sum(a['small']>0 for a in data),601)

    def test_bound_and_query_count(self):
        b=bound(RECORD,4)
        self.assertEqual((b.r,b.M,b.L,b.J),(34074090,16517,8255,4128))
        self.assertFalse(sufficient(RECORD,4,b.r-1))
        for hit in [RECORD,RECORD+1]:
            seen=[]
            self.assertEqual(first_true(RECORD,lambda j: seen.append(j) or j>=hit),hit)
            self.assertEqual((len(seen),seen[0],seen[-1]),(28,68139921,RECORD))

    def test_true_endpoint(self):
        n=343
        N=(9<<n)-1
        x=iterate(345946302,n-5,N)
        z,limit,ok=gate(x,n)
        self.assertFalse(ok)
        h=(2*(9<<(n%32))-z)%M
        y=(1<<64)+((h%2)<<160)+((h//2)<<256)
        self.assertNotEqual(x,y)
        self.assertEqual(gate(y,n),(z,limit,False))
        self.assertTrue(gate(iterate(x,1,N),n)[2])
        self.assertFalse(gate(iterate(y,1,N),n)[2])
        self.assertEqual(iterate(x,3,N),0)
        self.assertNotEqual(iterate(y,3,N),0)

    def test_history(self):
        rows=read('rung_history')
        self.assertEqual(len(rows),44)
        for key,diff in [('radix',20),('mixed',20),('low',21),('next_low',20)]:
            self.assertEqual(next(i for i in range(22) if rows[i][key]!=rows[i+22][key]),diff)
        for a in rows:
            if int(a['rung'])<20:
                self.assertEqual(int(a['next_low']),(int(a['low'])**2-2)%M)
        # Independent small-integer version of history loss.
        n=83415
        N=(9<<n)-1
        x=trace(9,5)
        y=x+(9<<64)
        for j in range(11):
            self.assertEqual(x%M,y%M)
            self.assertEqual(gate(x,n)==gate(y,n),j<10)
            if j==10:
                self.assertNotEqual(mixed_reference(x,n,12),mixed_reference(y,n,12))
            else:
                self.assertLess(2*max(x.bit_length(),y.bit_length())+48,n)
            x,y=(x*x-2)%N,(y*y-2)%N

    def test_windows(self):
        rows=read('rung_window')
        self.assertEqual(len(rows),250)
        self.assertEqual(sum(a['lo']!=a['hi'] for a in rows),16)
        self.assertEqual(sum(a['kind']=='dense' and int(a['n'])==RECORD for a in rows),18)
        for a in rows+read('rung_history')+read('rung_pair'):
            lo,hi=int(a['lo']),int(a['hi'])
            self.assertIn(hi-lo,[0,1])
            self.assertIn((int(a['mixed'])+int(a['next_low']))%M,[lo%M,hi%M])
            if a.get('kind')=='dense':
                self.assertEqual(lo,hi)

    def test_exact_pair(self):
        for n in [343,5891,262147]:
            N=(9<<n)-1
            x=2+(3<<((n-1)//2))
            y=x+(3<<((n+1)//4+8))
            self.assertEqual(gate(x,n),gate(y,n))
            self.assertEqual([iterate(z,1,N)%M for z in (x,y)],[2,2])
            self.assertEqual([iterate(z,2,N)%M for z in (x,y)],[12,77314129932])
        rows=read('rung_pair')
        for n in [262147,RECORD]:
            a,b,c,d=[x for x in rows if int(x['n'])==n]
            for key in ('low','radix','mixed','lo','hi','next_low'):
                self.assertEqual(a[key],c[key])
            self.assertEqual([int(x['next_low']) for x in [a,b,c,d]],[2,12,2,77314129932])
            self.assertTrue(all(x['lo']==x['hi'] for x in [a,b,c,d]))

    def test_pell(self):
        for n in (43,73,343):
            N=(9<<n)-1
            x,u,v=345946302,0,1
            for i in range(9):
                u,v=v,9*v-u
            for j in range(1,10):
                self.assertEqual(77*u*u,x*x-4)
                self.assertEqual(gcd(N,77*u*u),gcd(N,iterate(345946302,j,N)-2))
                u,x=x*u,x*x-2
        p=read('rung_probe')[0]
        self.assertEqual(tuple(map(int,p.values())),(RECORD,20,345946302,14871937,1,1))


if __name__=='__main__':
    unittest.main()
