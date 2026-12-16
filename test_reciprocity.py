"""Cross-check conditional predictions, certificates, factors and saved data."""
import unittest
from collections import Counter
from math import isqrt
from itertools import product
from endpoint_study import read
from lift_bound import minimum,profiles
import cyclotomic_target as cy
import octic_study as oc


def ints(name):
    return [{k:int(v) for k,v in r.items()} for r in read(name)]


def trial(N):
    return N>1 and all(N%p for p in range(2,isqrt(N)+1))


class Reciprocity(unittest.TestCase):
    def test_minimum(self):
        for x,D in [(4,2),(4,4),(6,3),(8,2)]:
            N=x**D+1
            table={}
            for p in product(range(-x,x+1),repeat=D):
                r=sum(c*x**i for i,c in enumerate(p))%N
                table[r]=min(table.get(r,N*N),sum(c*c for c in p))
            self.assertEqual(len(table),N)
            self.assertEqual(table,{r:minimum(x,D,r) for r in range(N)})
        rows=profiles()
        self.assertEqual(rows,ints("lift_energy"))
        self.assertEqual(len(rows),1988)
        for x,D in [(8,4),(8,8),(32,4)]:
            # Enumerate every vector inside the claimed forbidden ball,
            # for every odd exponent and both global signs.
            N=x**D+1
            b=isqrt(x//2)
            roots={b*(pow(x,D//4,N)+pow(x,-D//4,N))*pow(x,j,N)%N for j in range(2*D)}
            def check(j,budget,y):
                if j==D:
                    self.assertNotIn(y*y%N,roots)
                    return
                h=isqrt(budget)
                for v in range(-h,h+1):check(j+1,budget-v*v,y*x+v)
            check(0,x,0)

    def test_small(self):
        controls=ints("cyclotomic_small")
        self.assertEqual(controls,cy.controls())
        self.assertEqual(Counter(r["prime"] for r in controls),{0:659,1:55})
        for row in controls:
            m,s,a=row["m"],row["s"],row["a"]
            x=a<<s
            N=x**(1<<(m-1))+1
            if N.bit_length()<=32:self.assertEqual(trial(N),row["prime"])
            for k in range(1,row["k"]+1):
                t=cy.target(m,s,a,k)
                self.assertEqual(t,row["t"]*2**(row["k"]-k)%(1<<m))
            if N.bit_length()<120:
                for k in range(1,row["k"]+1):
                    self.assertEqual(pow(3,(N-1)>>k,N)==pow(x,cy.target(m,s,a,k),N),row["prime"])
        for args in [(2,7,1),(4,5,3),(4,5,32),(4,5,1,4),(6,10,1,7),(5,8,1,0)]:
            with self.assertRaises(ValueError):cy.target(*args)

    def test_lift(self):
        rows=ints("cyclotomic_lift")
        self.assertEqual(rows,cy.lifted_controls())
        self.assertEqual(Counter(r["sign"] for r in rows),{-1:6,1:6,0:205})
        for r in rows:
            m,s,a=r["m"],r["s"],r["a"]
            x=a<<s
            D=1<<(m-1)
            N=x**D+1
            h=cy.lift_value(m,s,a,N)
            self.assertEqual(pow(h,1<<m,N),N-1)
            if N.bit_length()<=32:self.assertEqual(trial(N),bool(r["sign"]))
        for args in [(6,9,5),(6,8,1),(6,7,1)]:
            with self.assertRaises(ValueError):cy.lift(*args)

    def test_large(self):
        rows=ints("cyclotomic_large")
        self.assertEqual(Counter((r["s"],bool(r["least_factor"])) for r in rows),
                         {(17,False):116,(17,True):55,(25,True):9,(25,False):16})
        for r in rows:
            x,q,t=r["b"],r["least_factor"],r["t"]
            self.assertEqual(x,r["a"]<<r["s"])
            self.assertEqual(cy.digits(x),r["digits"])
            self.assertEqual(t,cy.target(r["m"],r["s"],r["a"],r["k"]))
            if q:
                self.assertTrue(cy.factor_test(x,q,t))
                self.assertEqual(r["quotient_mismatch"],1)
        lifted=ints("cyclotomic_lift_large")
        self.assertEqual(len(lifted),8)
        self.assertEqual(sum(bool(r['least_factor']) for r in lifted),4)
        for r in lifted:
            m,s,a=r['m'],r['s'],r['a']
            x,q=r['x'],r['least_factor']
            self.assertEqual(x,a<<s)
            self.assertEqual((r['c'],r['u'],r['v']),cy.lift(m,s,a))
            self.assertEqual(cy.digits(x),r['digits'])
            if q:
                self.assertEqual(pow(x,1<<22,q),q-1)
                self.assertTrue(cy.factor_test(x,q,cy.target(m,s,a)))

    def test_tail_checksums(self):
        p=1000000007
        rows=ints('cyclotomic_tail')+ints('cyclotomic_lift_tail')
        self.assertEqual(len(rows),3)
        for r in rows:
            x=r['a']<<r['s']
            D=1<<22
            t=cy.target(23,r['s'],r['a'])
            self.assertEqual(r['t'],t)
            self.assertEqual((r['steps'],r['endpoint']),(r['k']-1,-1))
            def term(j):return (-1 if j>=D else 1)*pow(x,j%D,p)
            if r['k']==24:
                c,u,v=cy.lift(23,r['s'],r['a'])
                # The negative term has larger absolute value here.
                self.assertGreater(v-D,u)
                y=c*(term(u)+term(v))+pow(x,D,p)+1
            else:
                y=term(t)+(pow(x,D,p)+1 if t>=D else 0)
            self.assertEqual(y%p,r['target_check'])

    def test_schedule(self):
        rows=ints("octic_pairs")
        self.assertEqual(len(rows),432)
        self.assertEqual(sum(r["prime"] for r in rows),46)
        for r in rows:
            n,c=r['n'],r['c']
            p=oc.reference(n,c)
            self.assertEqual(oc.run_pair(n,c,r["target"],p),r)
            self.assertTrue(r['size_bound'])
            if n<=21:self.assertEqual(trial((c*c<<n)-1),p)
            if p:
                for j in {1,2,n//2,n-3}:
                    self.assertEqual(oc.run_pair(n,c,j,p)["first"],j)
            N=(c*c<<n)-1
            b=oc.pick(n,c)[1]
            A=c<<((n+1)//2)
            z=oc.iterate(oc.simple_seed(b,c,N),n-5,N)
            self.assertEqual(z in (A,N-A),p)
        for r in (0,17):
            with self.assertRaises(ValueError):oc.schedule(19,3,r)

    def test_orientation(self):
        entries=ints("octic_orientation")
        self.assertEqual(len(entries),920)
        seeds={v[0]:v for v in oc.gaussians()}
        for row in entries:
            n,c=row["n"],row["c"]
            N=(c*c<<n)-1
            seed=seeds[row['q']]
            j,_=oc.symbol(n,c,*seed)
            self.assertEqual(j,row['index'])
            z=oc.power(oc.point(seed,c,N),1<<(n-3),N)
            self.assertEqual(z,(row["real"],row["imag"]))
            h=c<<((n-1)//2)
            self.assertEqual(z,oc.power((h,h),-j%8,N))
        for r in read('octic_record'):
            data=seeds[int(r['q'])]
            j,terms=oc.symbol(oc.RECORD,3,*data)
            self.assertEqual(j,int(r["index"]))
            self.assertIn(tuple(int(r[k]) for k in ('t','sqrt2','pi','power','component')),terms)
        self.assertEqual([oc.symbol(oc.RECORD,3,*g)[0] for g in oc.pick(oc.RECORD)],[7,4])

    def test_norm_three(self):
        rows=read('octic_three')
        self.assertEqual(len(rows),251)
        for r in rows:
            n=int(r['n'])
            p=oc.reference(n,3)
            self.assertEqual(oc.norm_three(n),(r['mode'],p))
            self.assertEqual(p,int(r['prime']))

    def test_timings(self):
        cold=read('octic_ladder')
        warm=read('octic_warm')
        self.assertEqual((len(cold),len(warm)),(30,9))
        for r in cold:
            n=int(r['n'])
            a,b=map(int,(r["a"],r["b"]))
            self.assertEqual(oc.pick(n)[1][1:3],(a,b))
            if n==oc.RECORD:
                w=next(w for w in warm if (r['rep'],r['method'])==(w['rep'],w['method']))
                for k in ['steps','low','mod1e9p7','seed_low','status']:self.assertEqual(r[k],w[k])
                self.assertEqual(r['status'],'prefix')
            else:
                self.assertEqual(r['status'],'composite' if n in (35653,83413) else 'prime')
        prefix=ints('octic_prefix')
        self.assertEqual(len(prefix),24)
        for r in prefix:
            self.assertEqual({p['low'] for p in prefix if (p['method'],p['steps'])==(r['method'],r['steps'])},{r['low']})
