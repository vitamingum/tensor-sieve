"""Independent checks of the short-chain certificate and the optional random test."""
import csv
from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path
import subprocess
import unittest
from unittest.mock import patch

from projected_links import Projection,BITS
from link_bound import sweep
from link_control import false_data,test_weights as check_chosen
from study_links import CASES,DEST
from quarter_proth import bound
from study_twin import independent


class Links(unittest.TestCase):
    def test_seed_and_walk(self):
        for n,k in ((343,-9),(5893,-9),(35647,-9),(128,7),(616,7),(1804,7),(88066,7)):
            p,q=Projection(n,k,True),Projection(n,k)
            for a in (0,1,2,p.N-1,p.N//2,p.seed()):
                self.assertEqual(p.walk(a,11),q.walk(a,11))
            if n<6100:
                self.assertEqual(p.direct(),q.direct())
                self.assertEqual(q.direct(),independent(n,abs(k),1 if k>0 else -1)[1])
        self.assertEqual(bound(136279843,4).r-2,34074088)

    def test_untrusted_inputs(self):
        for n,k in ((343,-9),(1804,7)):
            p=Projection(n,k)
            data,_=p.produce(7)
            self.assertTrue(p.exact(data,7))
            self.assertTrue(p.exact(data,7,3))
            self.assertTrue(p.exact(data[:p.width],1))
            for i in range(7):
                altered=bytearray(data)
                altered[i*p.width]^=1
                self.assertFalse(p.exact(bytes(altered),7))
            for bad in (data[1:],data+b'X',bytearray(data),p.encode(p.N)+data[p.width:]):
                self.assertFalse(p.exact(bad,7))
            with self.assertRaises(ValueError):
                p.exact(data,0)
            with self.assertRaises(ValueError):
                p.exact(data,7,33)
        for args in ((73,7),(137,7),(343,9),(344,-9),(192,1),(190,5),(182,0)):
            with self.assertRaises(ValueError):
                Projection(*args)
        with self.assertRaises(ValueError):
            Projection(343,-9).random_check(b'',2)
        with self.assertRaises(ValueError):
            Projection(128,7).schedule(3)
        self.assertFalse(Projection(128,7).direct())
        with self.assertRaises(ValueError):
            Projection(128,7).produce(7)

    def test_independent_contractions(self):
        p=Projection(1804,7,True)
        ref=Projection(1804,7)
        _,raw=p.produce(3,6)
        xs=p.values(raw,7)
        weights=(1,2,1<<128,(1<<128)-1,0x3141592653589793,1)
        for w in range(1,9):
            self.assertEqual(p._aggregate(raw,xs,weights,w),ref._aggregate(raw,xs,weights,w))
        for q in (p,ref):
            self.assertTrue(q.random_check(raw,6))
            with patch('projected_links.randbits',return_value=(1<<128)-1):
                self.assertTrue(q.random_check(raw,6))
            self.assertFalse(q.random_check(raw[:-1],6))
            self.assertFalse(q.random_check(bytearray(raw),6))
            # An all-zero interior can kill both aggregates. GCD is essential.
            self.assertFalse(q.random_check(q.encode(0)*6+raw[-q.width:],6))

    def test_composite_and_weight(self):
        for native in (False,True):
            p,xs=false_data(native)
            raw=b''.join(map(p.encode,xs))
            self.assertFalse(p.direct())
            self.assertEqual((p.N.bit_length(),p.r,p.schedule(3)),(693,209,27))
            self.assertFalse(p.exact(raw,4))
            self.assertEqual(p.walk(xs[-1],127),p.N-1)
            self.assertTrue(check_chosen(p,xs,1))
            self.assertFalse(check_chosen(p,xs,2))
            with patch('projected_links.randbits',side_effect=[101,0]):
                self.assertTrue(p.random_check(raw,3))
            with patch('projected_links.randbits',side_effect=[101,1]):
                self.assertFalse(p.random_check(raw,3))

    def test_small_groups(self):
        # Exact small analogues. Endpoint fixed to order 2^b, group order <2^r.
        for b,h,m in ((2,1,2),(3,1,2),(2,1,3)):
            r=b+h*m
            Q=1<<(r-1)
            T=Q>>b
            best=0
            for path in product(range(Q),repeat=m):
                target=path[1:]+(T,)
                errs=[((x<<h)-y)%Q for x,y in zip(path,target)]
                self.assertGreaterEqual(max(Q//gcd(Q,e) for e in errs),1<<b)
                accepts=sum((sum(x*c for x,c in zip(errs[:-1],weights))+errs[-1])%Q==0
                            for weights in product(range(1,1+(1<<b)),repeat=m-1))
                best=max(best,accepts)
            self.assertEqual(Fraction(best,1<<(b*(m-1))),Fraction(1,1<<b))

    def test_minor_bounds(self):
        with (DEST/'links_minors.csv').open() as f:
            data=[tuple(map(int,row)) for row in list(csv.reader(f))[1:]]
        self.assertEqual(data,list(sweep()))
        self.assertEqual(sum(v[2] for v in data),4552)
        self.assertTrue(all(m==(1<<bound) and e==bound for _,_,_,m,e,bound in data))

    def test_saved(self):
        with (DEST/'links_proof.csv').open() as f:
            rows=list(csv.DictReader(f))
        self.assertEqual(tuple((int(x['n']),int(x['k'])) for x in rows),CASES)
        for row in rows:
            p=Projection(int(row['n']),int(row['k']),True)
            data=bytes.fromhex(row['exact_hex'])
            self.assertTrue(p.exact(data,int(row['blocks']),4))
            if p.k>0:
                self.assertTrue(p.random_check(bytes.fromhex(row['random_hex']),int(row['random_blocks'])))
        with (DEST/'links_time.csv').open() as f:
            ts=list(csv.DictReader(f))
        self.assertEqual(len(ts),15)
        for row in ts:
            p=Projection(int(row['n']),int(row['k']))
            self.assertEqual(p.depth,int(row['depth']))
            self.assertEqual(32*p.width,int(row['exact_bytes']))
            self.assertGreater(int(row['direct_ns']),0)
        # The standalone verifier must detect changes to both endpoint and layout.
        exe=DEST.parent/'build'/'replay_links'
        head,first=(DEST/'links_proof.csv').read_bytes().splitlines()[:2]
        self.assertEqual(subprocess.run([exe],input=head+b'\n'+first+b'\n',capture_output=True).returncode,0)
        for invalid in (first.replace(b',32,',b',31,',1),first.replace(b',480c',b',490c',1)):
            self.assertNotEqual(invalid,first)
            self.assertNotEqual(subprocess.run([exe],input=head+b'\n'+invalid+b'\n',capture_output=True).returncode,0)
