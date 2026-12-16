"""Independent integer checks for the grid screen and the quotient jump."""
from collections import Counter
from itertools import product
from math import prod,isqrt
import unittest
from audit_tensor_join import (ROOT,SIDE,X0,PARTS,axes,base,audit,certs,ranks)
from endpoint_study import read
from gfn_audit import D,digits,progression
from quotient_elliptic import jump,Q


class TensorJoin(unittest.TestCase):
    def test_grid(self):
        g=axes()
        self.assertEqual(prod(len(v) for v in g),1048576)
        self.assertEqual(base(g,0),X0)
        self.assertEqual(digits(X0),41149829)
        self.assertEqual(digits(base(g,SIDE**4-1)),47304394)
        self.assertEqual(len({prod(t) for t in product(*g)}),SIDE**4)
        self.assertTrue(all(a%2==0 for a in g[0]))
        self.assertTrue(all(min(a)==a[0] and max(a)==a[-1] for a in g))

    def test_factor(self):
        self.assertEqual(Q,247274277961729)
        self.assertEqual(Q-1,29477391*2*D)
        self.assertTrue(all(Q%j for j in range(2,isqrt(Q)+1)))
        v=X0
        rows=read('tensor_factor_trace')
        self.assertEqual(len(rows),23)
        for j,r in enumerate(rows):
            self.assertEqual((int(r['step']),int(r['residue'])),(j,v))
            if j<22:v=v*v%Q
        self.assertEqual(v,Q-1)
        self.assertEqual(pow(X0,D,Q),Q-1)

    def test_certificates(self):
        self.assertEqual(audit(),377074)
        g=axes()
        known={i:q for i,_,q in certs()}
        self.assertNotIn(0,known)
        for i,x,q in certs(ROOT/'results/tensor_join_extra.csv'):
            self.assertNotIn(i,known)
            self.assertTrue(1<<44<q<1<<48)
            self.assertEqual(base(g,i),x)
            self.assertEqual(pow(x,D,q),q-1)
            known[i]=q
        self.assertEqual(len(known),433049)
        self.assertEqual(len(set(known.values())),109922)
        self.assertEqual(known[0],Q)
        for stem in ('tensor_join_run','tensor_join_scan','tensor_join_screen','tensor_join_sorted','tensor_join_48'):
            r=read(stem)[0]
            self.assertEqual(int(r['composites'])+int(r['unknown']),SIDE**4)
            self.assertEqual((int(r['hits']),int(r['primes']),int(r['composites'])),
                             (557508,2080145,433049) if stem.endswith('48') else (466527,142214,377074))

    def test_bench(self):
        qs=progression()
        subset=[qs[j*len(qs)//512] for j in range(512)]
        g=axes()
        rows=read('tensor_join_bench')
        self.assertEqual(len(rows),88)
        for n in (4,8,16,32):
            counts=[]
            for q in subset:
                # Deliberately put the powers on different axes from C++.
                left=Counter(pow(x*z,D,q) for x in g[0][:n] for z in g[2][:n])
                right=Counter(-pow(y*w,-D,q)%q for y in g[1][:n] for w in g[3][:n])
                counts.append(sum(left[v]*right[v] for v in left))
            for r in rows:
                if int(r['side'])==n:
                    self.assertEqual(int(r['hits']),sum(counts[:int(r['primes'])]))

    def test_ranks(self):
        rows=read('tensor_join_rank')
        self.assertEqual(rows,[{k:str(v) for k,v in r.items()} for r in ranks()])
        g=axes()
        changed=sum(prod(z)<23**8 for z in product(*g))
        self.assertEqual(changed,538873)
        for split,lower in zip(PARTS,(386,453,470)):
            a,b,c,d=(g[i] for i in split)
            left=[v*w for v in a for w in b]
            right=[v*w for v in c for w in d]
            ns={sum(z*w<23**8 for w in right) for z in left}
            self.assertNotIn(0,ns)
            self.assertIn(1024,ns)
            self.assertEqual(len(ns)-1,lower)

    def test_jump(self):
        reference=read('factor_ladder')
        self.assertEqual(len(reference),3)
        for data,row in zip(reference,read('tensor_jump')):
            d=jump(int(data['sign']),int(data['seed']))
            self.assertEqual(d,{k:int(v) for k,v in row.items()})
            self.assertEqual(int(data['scalar_bits']),68348354)
            for name in ('intermediate','endpoint'):
                self.assertEqual(d[name],int(data[name]))
                self.assertLessEqual(d[name+'_scalar'].bit_length(),47)
        self.assertEqual(int(reference[0]['endpoint']),213640749063562)

    def test_targets(self):
        for stem,bits in [('tensor_targets',50),('tensor_deep',54)]:
            bases=[int(x) for x in (ROOT/'data'/(stem+'.csv')).read_text().splitlines()]
            rows=read(stem)
            self.assertEqual(bases,[int(r['base']) for r in rows])
            for r in rows:
                x,q=int(r['base']),int(r['least_factor'])
                self.assertEqual(int(r['bound_bits']),bits)
                if q:
                    self.assertTrue(1<q<1<<bits)
                    self.assertEqual(pow(x,D,q),q-1)
        self.assertEqual(int(read('tensor_targets')[0]['least_factor']),Q)
