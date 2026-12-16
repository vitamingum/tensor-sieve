"""Check the bisection signals, the collision deadline and both full-width runs."""
from collections import Counter
from itertools import combinations
from math import gcd,prod
import unittest

from collision_ladder import case,ladder,signals
from endpoint_study import read
from weight_fields import verify
from jump_study import RECORD
from proth_batch import primes


def rows(name):
    return [{key:int(v) for key,v in a.items()} for a in read(name)]


class Collisions(unittest.TestCase):
    def test_controls(self):
        cohort=rows('collision_ladder')
        self.assertEqual(len(cohort),18)
        for a in cohort:
            self.assertEqual(a,case(a['n'],a['d']))
            if a['prime']:
                self.assertEqual(a['first_two'],a['n'])
                self.assertTrue(0<=a['first_pair']<=a['n']-4)
        c=Counter((a['prime'],a['pair_mid']==1 and a['hit_mid']==1) for a in cohort)
        self.assertEqual(c,{(1,True):3,(1,False):1,(0,True):5,(0,False):9})
        self.assertEqual([a['n'] for a in cohort if a['first_pair']==a['n']-4],[43])

    def test_monotone(self):
        for a in rows('collision_ladder')[:-1]:
            n,d=a['n'],a['d']
            N=(9<<n)-1
            prior=(1,1)
            first=[-1,-1]
            for j,v in enumerate(ladder(n,d,n)):
                g=signals(v,N)
                for i in range(2):
                    self.assertEqual(g[i]%prior[i],0)
                    if first[i]<0 and g[i]>1:first[i]=j
                prior=g
            self.assertEqual(first,[a['first_pair'],a['first_two']])

    def test_order_bound(self):
        # Check all pairs of traces at each small odd prime, including mixed tori.
        for q in primes(251):
            if q==2:continue
            h=max((x&-x).bit_length()-1 for x in (q-1,q+1))
            values=list(range(q))
            for j in range(1,h+6):
                nxt=[(x*x-2)%q for x in values]
                if j>h:
                    self.assertEqual(len(set(values)),len(set(nxt)))
                values=nxt

    def test_saved_runs(self):
        direct=rows('tensor_prefix')
        for a in direct[:-1]:
            v=list(ladder(a['n'],a['d'],a['steps']))[-1]
            N=(9<<a['n'])-1
            w=(2,)+v
            differences=[w[i]-w[j] for i in range(1,6) for j in range(i)]
            self.assertEqual(gcd(prod(differences),N),a['gcd'])
            self.assertEqual((prod(differences)%N)%1000000007,a['prod_check'])
            self.assertEqual(sum(1<<i for i,x in enumerate(differences) if gcd(x,N)>1),a['mask'])
        replay=rows('tensor_prefix_replay')[0]
        main=direct[-1]
        for k in main:
            if k not in ['p','trace_ms','group_ms']:self.assertEqual(main[k],replay[k])
        for p,key in [(main['p'],'weight'),(replay['p'],'weight_compact')]:
            self.assertIn(p,[x[2] for x in verify(key) if x[0]==RECORD])
        self.assertNotEqual(main['p'],replay['p'])
        self.assertEqual((main['n'],main['d'],main['steps'],main['gcd']),(RECORD,377,128,1))
        self.assertEqual(main['base'],int(read('weight_cold')[0]['low64']))

if __name__=='__main__':
    unittest.main()
