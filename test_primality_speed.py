import csv
from pathlib import Path
import subprocess
import unittest

import primality_speed as speed


class TestSpeedComparison(unittest.TestCase):
    def test_recorded_timings(self):
        rows=speed.summarize()
        self.assertEqual(len(rows),21)
        with (speed.RESULTS/'primality_speed.csv').open(newline='') as f:
            saved=list(csv.DictReader(f))
        self.assertEqual(saved,[{k:str(v) for k,v in row.items()} for row in rows])
        for row in rows:
            for method in speed.METHODS[1:]:
                self.assertAlmostEqual(row['tensor_over_'+method]*row[method+'_us'],
                                       row['tensor_us'],delta=1e-6)
            self.assertLessEqual(row['tensor_min_us'],row['tensor_us'])
            self.assertLessEqual(row['tensor_us'],row['tensor_max_us'])

    @unittest.skipUnless(Path('build/primality_speed').is_file(),'build the CPU benchmark')
    def test_fresh_runs(self):
        lines=subprocess.check_output(['build/primality_speed','smoke'],text=True).splitlines()
        rows=list(csv.DictReader(lines))
        self.assertEqual(len(rows),10)
        for r in rows:
            if r['p']=='23':self.assertEqual(r['verdict'],'composite')
            elif r['method'] in ('mr3','gmp25'):self.assertIn(r['verdict'],('probable','prime'))
            else:self.assertEqual(r['verdict'],'prime')


if __name__=='__main__':unittest.main()
