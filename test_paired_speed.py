from pathlib import Path
import csv
import subprocess
import unittest
import paired_speed as speed
from paired_generator import Center


class PairedSpeed(unittest.TestCase):
    def test_clock_summary(self):
        rows=speed.summarize()
        self.assertEqual(len(rows),13)
        self.assertEqual(sum(r['pairs'] for r in rows if r['dataset']=='broad'),8680)
        for data,filename in [(rows,'summary'),(speed.widths(),'width_summary')]:
            self.assertEqual([{k:str(v) for k,v in r.items()} for r in data],
                             speed.load(speed.path(filename)))

    def test_width_samples(self):
        rows=speed.load(speed.path('rounds'))
        self.assertEqual(len(rows),64)
        for i in range(25,41):
            one=[r['method'] for r in rows if int(r['round'])==i]
            self.assertCountEqual(one,speed.FAST)

    def test_fixed_truth(self):
        data=speed.load(speed.path('fixed'))
        for k,_ in speed.FIXED:
            pair=Center.family(k)
            mask=sum(1 if n<pair.t() else 2 for n in pair.evaluate())
            self.assertEqual([int(r['truth']) for r in data if int(r['h'])==pair.h],[mask]*7)

    def test_fuse_and_project(self):
        for t in [32,448,2112,9<<63]:
            for lower in [0,1,t//2,t-2]:
                for b in [0,1,t//2,t]:
                    a=lower
                    x=a+(t-1)*((a-b)*pow(2,-1,t+1)%(t+1))
                    for _ in range(6):
                        self.assertEqual((x%(t-1),x%(t+1)),(a,b))
                        x=(x*x-t-1)%(t*t-1)
                        a,b=(a*a-2)%(t-1),b*b%(t+1)

    @unittest.skipUnless(Path(speed.EXE).is_file(),'optional native comparison')
    def test_live(self):
        self.assertEqual(subprocess.check_output([speed.EXE,'check'],text=True),'ok\n')
        cases=[Center.family(k) for k in range(1,21)]+[Center(1024,388737)]
        lines=[f'{pair.h} {pair.j} -1 1 1' for pair in cases]
        raw=subprocess.check_output([speed.EXE],input='\n'.join(lines)+'\n',text=True)
        for row,c in zip(csv.DictReader(raw.splitlines()),cases,strict=True):
            expected=sum(1 if v<c.t() else 2 for v in c.evaluate())
            self.assertEqual(int(row['truth']),expected)


if __name__=='__main__':unittest.main()
