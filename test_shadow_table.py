"""Small exhaustive and adversarial checks of the carry table."""
from itertools import product
from pathlib import Path
import subprocess
import tempfile
import unittest

import circular_table as cyclic
import shadow_table as signed
from table_rank import audit


def elementary(a,b,sign):
    out=[0]*len(a)
    for i,v in enumerate(a):
        for j,w in enumerate(b):
            out[(i+j)%len(a)]+=v*w*(sign if i+j>=len(a) else 1)
    return tuple(out)


def value(a,x):
    return sum(v*x**i for i,v in enumerate(a))


class Signed(unittest.TestCase):
    def test_product_and_undo(self):
        for a in product(range(-2,3),repeat=4):
            if not any(a):continue
            v,L=signed.undo(a)
            self.assertGreater(L,0)
            self.assertEqual(elementary(a,v,-1),(L,0,0,0))
            self.assertEqual(signed.contract(a,v),elementary(a,v,-1))

    def test_local(self):
        a=(2,-1,-1,1)
        b=(3,1,-3,-2)
        h=(0,0,-1,0)
        self.assertTrue(signed.local(8,a,b,h))
        self.assertEqual(elementary(a,b,-1),(0,0,-8,1))
        self.assertFalse(signed.local(8,a,b,h[::-1]))
        self.assertFalse(signed.local(8,(0,)*4,b,(0,)*4))
        self.assertFalse(signed.local(8,(8,-1,0,0),(1,0,0,0),(1,0,0,0)))
        self.assertFalse(signed.local(8,a,b,(0.,0,-1,0)))

    def test_small(self):
        expected={2:{8,12,18,22,28,30},4:{8,10,12,14,18,22},8:set()}
        for d,end in [(2,30),(4,24),(8,4)]:
            for x in range(2,end+1,2):
                cert,_=signed.direct(x,d)
                self.assertEqual(cert is not None,x in expected[d],(x,d))
                if cert:
                    a,b,h=cert
                    self.assertTrue(signed.local(x,*cert))
                    A,B=value(a,x),value(b,x)
                    N=x**d+1
                    self.assertTrue(0<abs(A)<N and 0<abs(B)<N)
                    self.assertEqual(A*B%N,0)

    def test_minimum_cell_size(self):
        # Independent brute force. The x-height trivial table is always available.
        for x,d,minimum in [(2,2,2),(4,2,4),(8,2,6),(2,4,2)]:
            best=x
            for a in product(range(1-x,x),repeat=d):
                if not any(a):continue
                for b in product(range(1-x,x),repeat=d):
                    if not any(b):continue
                    if value(a,x)*value(b,x)%(x**d+1)==0:
                        best=min(best,max(map(abs,a))*max(map(abs,b)))
            self.assertEqual(best,minimum)

    def test_carry_pruning(self):
        for x in (2,4,6,8,10,12):
            slow,_=signed.shadow(x,4,False)
            fast,_=signed.shadow(x,4)
            direct,_=signed.direct(x,4)
            self.assertEqual(slow,fast)
            self.assertEqual(bool(fast),bool(direct))

    def test_carry_enumeration(self):
        for a in signed.patterns(4,2):
            v,L=signed.undo(a)
            radius=(sum(map(abs,a))-1)//2
            brute=set()
            for h in signed.patterns(4,radius):
                z=elementary(v,h,-1)
                if 2*max(map(abs,z))<L:
                    brute.add(max(signed.columns(z),key=lambda u:max(u,tuple(-t for t in u))))
            normalized={max(z,tuple(-t for t in z)) for z in brute}
            self.assertEqual(normalized,{z for z,_ in signed.visible(a)})

    def test_limits(self):
        for x,d in ((1,4),(3,4),(4,3),(4,1),(2,32)):
            with self.assertRaises(ValueError):signed.direct(x,d)
        with self.assertRaises(ValueError):signed.direct(10,4,2)


class Circular(unittest.TestCase):
    def test_dilation(self):
        for p in (3,5,7):
            for a in cyclic.placements(p):
                v,L=cyclic.all_other_copies(a)
                c=elementary(a,v,1)
                self.assertEqual(abs(c[0]),L)
                self.assertEqual(c,(c[0],-c[0])+(0,)*(p-2))

    def test_results(self):
        for p in (3,5,7,11,13,23,29,37):
            verdict,cert,_=cyclic.projected(p,limit=20000,row_limit=5000)
            self.assertEqual(verdict,'composite' if p in (11,23,29,37) else 'prime')
            if p<=11:self.assertEqual(cyclic.mersenne(p)[0],verdict)
            if cert:
                a,b,h=cert
                self.assertTrue(cyclic.local(*cert))
                self.assertFalse(cyclic.local(a,b,(h[0]+1,)+h[1:]))
                N=2**p-1
                self.assertTrue(0<abs(value(a,2))<N and 0<abs(value(b,2))<N)
                self.assertEqual(value(a,2)*value(b,2)%N,0)

    def test_refuse(self):
        self.assertFalse(cyclic.local((1,)*3,(1,0,0),(1,)*3))
        self.assertEqual(cyclic.projected(13,limit=0)[0],'unfinished')
        self.assertEqual(cyclic.projected(13,row_limit=1)[0],'unfinished')
        self.assertEqual(cyclic.mersenne(13,limit=1)[0],'unfinished')
        with self.assertRaises(ValueError):cyclic.projected(9)


class TensorRank(unittest.TestCase):
    def test_all_paired_cuts(self):
        for args,cuts,minor in [((2,8,1),127,16),((6,4,1),7,9),((2,13,-1),63,8)]:
            stats=audit(*args)
            self.assertIsNone(stats['impossible_difference'])
            self.assertEqual((stats['cuts'],stats['biggest_minor']),(cuts,minor))

    def test_obstruction(self):
        for args in [(8,4,1),(2,11,-1)]:
            stats=audit(*args)
            d,n=stats['impossible_difference'],stats['n']
            self.assertTrue(0<d<n)
            self.assertTrue(all(d*t%n!=1 for t in range(n)))


class Record(unittest.TestCase):
    @unittest.skipUnless(Path('build/shadow_record').is_file(),'build optional native checker')
    def test_corruption(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'table.bin'
            def run(mode):
                return subprocess.run(['build/shadow_record',mode,str(path)],capture_output=True)
            self.assertEqual(run('build').returncode,0)
            self.assertEqual(path.stat().st_size,8*((1<<22)+3))
            output=run('check')
            self.assertEqual(output.returncode,0)
            self.assertIn(b',7145,442363,448215,3234844723,698576,2797482,698246,',output.stdout)
            with path.open('r+b') as f:
                f.seek(24)
                digit=f.read(1)
                f.seek(24)
                f.write(bytes([digit[0]^1]))
            self.assertIn(b'local equation',run('check').stderr)
            with path.open('r+b') as f:f.truncate(10)
            self.assertIn(b'format',run('check').stderr)


if __name__=='__main__':unittest.main()
