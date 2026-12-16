import csv
from math import gcd,isqrt
from pathlib import Path
import subprocess
import unittest
from paired_generator import Center, trace_fraction, primes_to, sieve_pairs
from paired_study import certify,RESULTS


def records(name):
    with (RESULTS/('paired_'+name+'.csv')).open() as f:return list(csv.DictReader(f))


def small_prime(n):
    return n>1 and all(n%i for i in range(2,isqrt(n)+1))


class Paired(unittest.TestCase):
    def test_four_possible_answers(self):
        for t,primes in [(176,()),(32,(31,)),(448,(449,)),(2112,(2111,2113))]:
            c=Center.from_integer(t)
            self.assertEqual(c.t(),t)
            self.assertEqual(c.evaluate(),primes)

    def test_bounds(self):
        for h,j in [(2,1),(4,13),(4,15),(6,2),(7,-1),(17,1.0),(6,1)]:
            with self.assertRaises(ValueError):Center(h,j)
        for k in [0,-1,2.0,True]:
            with self.assertRaises(ValueError):Center.family(k)

    def test_direct_constant(self):
        self.assertEqual(trace_fraction(9),(-8483805110,10604499373))
        for k in range(1,20):
            c=Center.family(k)
            self.assertEqual(c.t()%13,6 if k%2 else 7)
            self.assertEqual((c.seed(c.product())*10604499373+8483805110)%c.product(),0)
        self.assertEqual(Center.family(10).evaluate(),(83010348331692982271,83010348331692982273))

    def test_small_exhaustive(self):
        tested=0
        for h in range(3,12):
            for j in range(1,(1<<h)-2,2):
                if (j<<h)%13 not in (6,7):continue
                c=Center(h,j)
                expected=tuple(n for n in (c.t()-1,c.t()+1) if small_prime(n))
                self.assertEqual(c.evaluate(),expected)
                tested+=1
        self.assertGreater(tested,300)

    def test_sieve(self):
        for h in (10,16):
            expected=[j for j in range(3,500,6) if (j<<h)%13 in (6,7)
                      and all((j<<h)%p not in (1,p-1) for p in primes_to(71))]
            self.assertEqual([c.j for c in sieve_pairs(h,499,71)],expected)

    def test_order_and_trace(self):
        for k in range(1,18):
            c=Center.family(k)
            for n in c.evaluate():
                t=c.seed(n)
                # Expand the pair multiplication independently for the top axis.
                a,b=0,1
                for _ in range(c.h-1):a,b=(a*a-b*b)%n,(2*a*b+t*b*b)%n
                self.assertEqual((a,b),(n-1,0))

    def test_prime_certificates(self):
        rows=records('primes')
        self.assertEqual(len(rows),2401)
        for r in rows:
            c=Center(int(r['h']),int(r['j']))
            sign=int(r['sign'])
            self.assertEqual(c.t()+sign,int(r['prime_decimal']))
            self.assertTrue(certify(c,sign,int(r['second_u'])))
        expected={(int(r['h']),int(r['j']),s) for r in records('scan')
                  for s,mask in [(-1,1),(1,2)] if mask&int(r['mask'])}
        self.assertEqual(expected,{(int(r['h']),int(r['j']),int(r['sign'])) for r in rows})

    def test_counts(self):
        rows=records('scan')
        self.assertEqual(len(rows),8680)
        self.assertEqual(sum(r['mask']=='3' for r in rows),214)
        self.assertEqual(sum(int(r['mask']).bit_count() for r in rows),2401)

    def test_large_record(self):
        rows=records('screen')
        self.assertEqual(len(rows),38)
        for r in rows:
            k=int(r['k'])
            h=6*k+3
            self.assertEqual(int(r['h']),h)
            for sign,field in ((-1,'minus_factor'),(1,'plus_factor')):
                f=int(r[field])
                if f:
                    self.assertTrue(1<f<=int(r['max_factor_checked']))
                    self.assertEqual((9*pow(2,h,f)+sign)%f,0)
        survivors=[r['k'] for r in rows if r['minus_factor']==r['plus_factor']=='0']
        self.assertEqual(survivors,['22833448','22833508'])
        record=records('record')[0]
        self.assertEqual(record['k'],survivors[0])
        c=Center.family(int(record['k']))
        a,b=c.fraction()
        self.assertEqual((a+int(record['lift'])*(81*pow(2,2*c.h,b)-1))%b,0)
        self.assertEqual(record['status'],'unclassified')
        for _ in range(int(record['completed_steps'])):
            a,b=a*a-2*b*b,b*b
        self.assertEqual((a,b),(int(record['checkpoint_num']),int(record['checkpoint_den'])))
        lift=int(record['checkpoint_lift'])
        self.assertEqual((a+lift*(81*pow(2,2*c.h,b)-1))%b,0)
        self.assertTrue(0<lift<b)

    @unittest.skipUnless(Path('build/paired_search').is_file(),'native optional')
    def test_joint_split(self):
        pairs=[Center.family(k) for k in range(1,50)]+[Center(1024,388737)]
        text=''.join(f'{c.h} {c.j}\n' for c in pairs)
        data=subprocess.check_output(['build/paired_search','compare'],input=text,text=True)
        for c,row in zip(pairs,csv.DictReader(data.splitlines()),strict=True):
            mask=sum(1 if n<c.t() else 2 for n in c.evaluate())
            self.assertEqual(mask,int(row['mask']))


if __name__=='__main__':unittest.main()
