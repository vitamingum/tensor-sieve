"""Recompute the medians in WEIGHTED.md from the checked raw observations."""
import csv
from statistics import median

from weight_fields import OUT,verify


def read(name):
    with (OUT/('weight_'+name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def ms(rows,key,div=1):
    return median(int(r[key]) for r in rows)/1e6/div


def summary():
    print('verified fields',len(verify()))
    for name in ('full','dense','record','compact','prefix','hybrid'):
        rows=read(name)
        if not rows or any(x['status']!='match' for x in rows):
            raise ValueError(name)
        for n in sorted(set(int(x['n']) for x in rows)):
            group=[x for x in rows if int(x['n'])==n]
            by_mode=[[x for x in group if int(x['method'])==m] for m in range(3)]
            whole=[ms(x,'total_ns') if x else None for x in by_mode]
            print(name,n,'total ms [GMP, single, parallel]',whole)
            if name in ('dense','record','compact'):
                step=[ms(x,'steps_ns',int(x[0]['steps'])) for x in by_mode]
                print('  ms per step',step,'ratios',step[0]/step[1],step[1]/step[2],step[0]/step[2])
                if name=='record':
                    print('  days if sustained',step[-1]*(n-2)/86400000)
            print('  speedup vs GMP, by mode',[round(whole[0]/t,4) for t in whole if t])
    cold=read('cold')
    g,h=ms(cold,'gmp_ns'),ms(cold,'hybrid_ns')
    print('cold ms',g,h,'ratio of medians',g/h,'paired ratios',
          [int(x['gmp_ns'])/int(x['hybrid_ns']) for x in cold])
    print('cold search ms',ms(cold,'search_ns'),'cert+file ms',ms(cold,'cert_file_ns'))
    f=read('float')
    print('float ms/step',ms(f,'dwt_ns',4),'max fractional part',max(float(x['peak']) for x in f),
          'comparisons',[(x['guard'],x['status']) for x in f])


if __name__=='__main__':
    summary()
