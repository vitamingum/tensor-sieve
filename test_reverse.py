"""Tests for the multiplicative parity transform and the block implementations."""
from pathlib import Path
from math import gcd,isqrt
from io import StringIO
import csv,subprocess,unittest
from reverse_tensor import stages,positions,prefix_engine,count_pairs,iroot
from zero_product_sieve import paint,rank_mod_two,product_sieve

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'results'
BUILD=ROOT/'build'


def read(name):
    with (DATA/f'reverse_{name}.csv').open() as f:return list(csv.DictReader(f))


def conventional(limit):
    flags=bytearray([1])*(limit+1)
    flags[0]=flags[1]=0
    for d in range(2,isqrt(limit)+1):
        if flags[d]:
            flags[d*d::d]=bytes((limit-d*d)//d+1)
    return [i for i,v in enumerate(flags) if v]


def reference_primes(n):
    primes=conventional(n)
    powers=set()
    for p in primes:
        u=p
        while u<=n:
            powers.add(u)
            u*=p
    return set(primes),powers


class Reverse(unittest.TestCase):
    def test_dense(self):
        for n in [1,2,3,4,7,8,16,31,32,49,50,511,512,65536,100000,1000000]:
            state=dict(stages(n))
            primes,powers=reference_primes(n)
            self.assertEqual(set(positions(state['primes'])),primes)
            self.assertEqual(set(positions(state['prime_powers'])),powers)

    def test_cancellation(self):
        n=2000
        states=list(stages(n))
        v=[0]*(n+1)
        for a in range(1,n):
            for b in range(a+1,n//a+1):v[a*b]^=1
        self.assertEqual(list(positions(states[0][1])),[j for j in range(n+1) if v[j]])
        for name,mask in states[1:-2]:
            e=int(name.split('_')[-1])
            temp=v.copy()
            for d in range(2,iroot(n,e)+1):
                for j in range(1,n//d**e+1):temp[j*d**e]^=v[j]
            v=temp
            self.assertEqual(list(positions(mask)),[j for j in range(n+1) if v[j]])
        for j in range(2,n+1):
            coprime=sum(j%i==0 and i<j//i and gcd(i,j//i)==1 for i in range(1,isqrt(j)+1))
            self.assertEqual(v[j],coprime%2)

    def test_roots(self):
        for k in range(2,13):
            for base in (2,3,11,213,12345671):
                n=base**k
                self.assertEqual([iroot(n+i,k) for i in (-1,0,1)],[base-1,base,base])

    def test_prefix(self):
        powers,primes=prefix_engine()
        pset,qset=reference_primes(5000)
        lastp=lastq=0
        for n in range(1,5001):
            self.assertEqual(primes(n)^lastp,int(n in pset))
            self.assertEqual(powers(n)^lastq,int(n in qset))
            lastp,lastq=primes(n),powers(n)

    def test_slices(self):
        pairs,_=product_sieve(240)
        for n in range(2,241):
            predicted=2*(count_pairs(n)-count_pairs(n-1))+(isqrt(n)**2==n)-2
            self.assertEqual(rank_mod_two(paint(n,pairs[n])),predicted)

    def test_mersenne(self):
        for row in read('mersenne')+read('compare'):
            p=int(row['p']);n=(1<<p)-1
            small=list(map(int,row['lower_divisors'].split()))
            self.assertEqual(small,sorted(set(small)))
            self.assertTrue(all(1<d<=isqrt(n) and n%d==0 for d in small))
            self.assertEqual(int(row['rank']),2*len(small))
            lucas=4
            for _ in range(p-2):lucas=(lucas*lucas-2)%n
            self.assertEqual(lucas==0,not small)
        for p in [61,67,73]:
            matched=[r['lower_divisors'] for r in read('compare') if int(r['p'])==p]
            self.assertEqual((len(matched),len(set(matched))),(6,1))

    @unittest.skipUnless((BUILD/'reverse_prefix').exists(),'build the native programs first')
    def test_bisection(self):
        bounds=[(2,3),(14,16),(2,49),(49,61),(2,1000),(8406,11287),(999000,1000000)]
        stream=''.join(f'{lo} {hi}\n' for lo,hi in bounds)
        ans=subprocess.check_output([BUILD/'reverse_prefix'],input=stream,text=True)
        prime=conventional(1000000)
        for (lo,hi),r in zip(bounds,csv.DictReader(StringIO(ans)),strict=True):
            hits=[x for x in prime if lo<=x<=hi]
            self.assertEqual(len(hits)%2,int(r['odd']))
            if len(hits)%2:self.assertIn(int(r['prime_or_zero']),hits)
            else:self.assertEqual(int(r['prime_or_zero']),0)

    def test_large_returns(self):
        for r in read('queries'):
            n=int(r['prime_or_zero'])
            if not n:continue
            self.assertTrue(int(r['lo'])<=n<=int(r['hi']))
            if n<10**14:
                self.assertTrue(all(n%d for d in range(2,isqrt(n)+1)))
            else:
                with (DATA/'reverse_window_61.csv').open() as f:
                    self.assertTrue(any(int(row['N'])==n and int(row['rank'])==0 for row in csv.DictReader(f)))

if __name__=='__main__':unittest.main()
