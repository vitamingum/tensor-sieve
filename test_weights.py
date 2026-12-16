"""Cross-check the integer tensor, its field diagonalization and the saved CPU trials."""
import csv
import json
from itertools import combinations,combinations_with_replacement
import subprocess
import unittest

from projected_links import Projection
from study_twin import jacobi
from twin_tensor import trace
from weight_fields import verify,verify_rows,OUT,ROOT
from weight_summary import read
from weight_optimal import worst,saturated


def basis(i,n,d,split=True):
    return (1<<((i*n+d-1)//d))*(3**((2*i+d-1)//d) if split else 9**((i+d-1)//d))


def extremum(n,d,split):
    def b(i):
        return basis(i,n,d,split)
    return sum(b(i+1)*b(d-i)//(4*b(d-1)) for i in range(d))


class Weighted(unittest.TestCase):
    def test_sharp_bound(self):
        for d in (8,16,32,64,128):
            for r in range(1,d//4,2):
                n=5*d+r
                for split in (True,False):
                    c=saturated([basis(i,n,d,split) for i in range(d+1)])
                    self.assertEqual(c[0],worst(n,d,split))
                    self.assertEqual(c[0],max(c))
        for split,bits in ((True,58),(False,59)):
            self.assertEqual((2*worst(136279843,2**23,split)+1).bit_length(),bits)

    def test_all_small_ladders(self):
        n,d=17,8
        def admissible(v):
            vv=v+tuple(v[-1]+a for a in v[1:])
            return all(v[i]+v[j]>=vv[i+j] for i in range(d) for j in range(d))
        binary=[(0,)+u+(n,) for u in combinations(range(1,n),d-1)]
        ternary=[(0,)+u+(2,) for u in combinations_with_replacement(range(3),d-1)]
        best=[basis(i,n,d) for i in range(d+1)]
        minimizers=[]
        for a in filter(admissible,binary):
            for t in filter(admissible,ternary):
                ladder=[(1<<b)*3**v for b,v in zip(a,t)]
                if max(saturated(ladder))<=worst(n,d):
                    minimizers.append(ladder)
        self.assertEqual(minimizers,[best])

    def test_fields(self):
        for prefix,count in [('weight',12),('weight_compact',1)]:
            rows=verify(prefix)
            self.assertEqual(len(rows),count)
            certs=json.loads((OUT/(prefix+'_lucas.json')).read_text())
            n,l,p,root,twist,C=rows[0]
            self.assertEqual((n,l),(136279843,23))
            self.assertTrue(2*C<p<1<<60)
            self.assertEqual(pow(twist,1<<l,p),9*pow(2,n,p)%p)
            self.assertEqual(pow(root,1<<(l-1),p),p-1)
            with self.assertRaises(ValueError):
                verify_rows(certs,[(n,l,p,root,twist+1,C)])
            certs[str(p)][0]=1
            with self.assertRaises(ValueError):
                verify_rows(certs,rows)

    def test_direct_tensor_and_dft(self):
        n,l,p,w,t,C=next(x for x in verify() if x[0]==343)
        d=1<<l
        b=[basis(i,n,d) for i in range(2*d+1)]
        N=b[d]-1
        scales=[b[i]*pow(t,-i,p)%p for i in range(d)]
        rad=[b[i+1]//b[i] for i in range(d)]
        for x in ([-r//2 for r in rad],[(i*2017559+1)%r-r//2 for i,r in enumerate(rad)]):
            c=[0]*d
            for i in range(d):
                for j in range(d):
                    k=(i+j)%d
                    v,rem=divmod(b[i]*b[j],b[i+j])
                    self.assertEqual(rem,0)
                    self.assertIn(v,(1,2,3,6))
                    self.assertEqual(scales[i]*scales[j]%p,scales[k]*v%p)
                    c[k]+=v*x[i]*x[j]
            self.assertLessEqual(max(map(abs,c)),C)
            fx=[sum(scales[i]*x[i]*pow(w,i*k,p) for i in range(d))%p for k in range(d)]
            for i in range(d):
                r=sum(fx[k]**2*pow(w,-k*i,p) for k in range(d))*pow(d*scales[i],-1,p)%p
                self.assertEqual(r-p if r>p//2 else r,c[i])
            a=sum(b[i]*x[i] for i in range(d))
            self.assertEqual((a*a-2)%N,(sum(b[i]*c[i] for i in range(d))-2)%N)

    def test_compact_obstruction(self):
        for d in (4,8,16,32,64):
            for r in range(1,d,2):
                n=d*5+r
                self.assertEqual(extremum(n,d,False),9*(d+r-1)*(1<<9))
                self.assertEqual(extremum(n,d,True),3*(d+r-1)*(1<<9))
        n,l,p,_,_,C=verify('weight_compact')[0]
        d=1<<l
        c=9*(d+n%d-1)*(1<<31)
        self.assertLess(C,p//2)
        self.assertLess(p//2,c)
        self.assertLess(c,p)
        self.assertGreater(verify()[0][2],2*18*(d+3*(n%d)+320)*(1<<30))
        self.assertEqual(read('stress'),[{'n':str(n),'logd':str(l),'tests':'4','status':'pass'}])

    def test_native(self):
        verify()
        out=subprocess.check_output([ROOT/'build'/'weight_run',OUT/'weight_fields.csv','check'],text=True)
        rows=list(csv.DictReader(out.splitlines()))
        self.assertEqual(rows,read('checks'))
        self.assertEqual(sum(int(x['tests']) for x in rows),640)
        self.assertTrue(all(x['status']=='pass' for x in rows))

    def test_complete(self):
        positives={343,5893,23647,35647,83415}
        factors={35653:1063,83413:4127}
        rows=read('full')
        self.assertEqual({int(x['n']) for x in rows},positives|set(factors))
        for n in positives|set(factors):
            p=Projection(n,-9)
            a={23647:11,35647:11,83415:5}.get(n,9)
            self.assertEqual((jacobi(a+2,p.N),jacobi(a-2,p.N)),(-1,1))
            self.assertEqual(trace(9,a,p.N),p.seed())
            if n in factors:
                self.assertEqual(p.N%factors[n],0)
            if n<=5893:
                self.assertEqual(p.direct(),n in positives)
            subset=[x for x in rows if int(x['n'])==n]
            self.assertEqual(len(subset),6 if n<=5893 else 9)
            for x in subset:
                self.assertEqual((int(x['steps']),int(x['zero']),x['status']),(n-2,int(n in positives),'match'))

    def test_prefix_and_dense(self):
        for name,count in [('record',18),('dense',36),('prefix',2),('hybrid',2),('compact',18)]:
            rows=read(name)
            self.assertEqual(len(rows),count)
            for x in rows:
                g=[y for y in rows if (y['n'],y['rep'],y['method'])==(x['n'],x['rep'],'0')]
                self.assertEqual(len(g),1)
                self.assertEqual((x['status'],x['low64'],x['zero']),('match',g[0]['low64'],g[0]['zero']))
        cold=read('cold')
        self.assertEqual(len(cold),3)
        self.assertEqual(len({x['sha256_gmp_raw'] for x in cold}),1)
        for x in cold:
            self.assertEqual((x['steps'],x['status'],x['low64']),('128','match',read('hybrid')[0]['low64']))
            self.assertEqual(int(x['p']),verify()[0][2])
            self.assertGreater(int(x['hybrid_ns']),int(x['search_ns'])+int(x['cert_file_ns']))
        gmp=[x['low64'] for x in read('record') if x['method']=='0']
        self.assertEqual(gmp,[x['low64'] for x in read('compact') if x['method']=='2'])
        self.assertEqual(gmp,[x['low64'] for x in read('float') if x['status']=='match'])


if __name__=='__main__':
    unittest.main()
