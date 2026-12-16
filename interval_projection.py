"""Project inner-loop rates into costs. Every duration beyond the samples is a scenario."""
import csv
from math import log2
from pathlib import Path
from statistics import median
from prime_interval import height

OUT=Path(__file__).resolve().parent/'results'
DAY=86400
FIRST,SECOND=22833448,22833508


def rows(name):
    with (OUT/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def bits(keys):
    # For these short lists of very large operands the +/-1 perturbations
    # cannot move the product past a power of two. After removing 2^sum(h)
    # the result is within one of the odd integer 9^len(keys).
    if not 1<=len(keys)<=64 or min(map(height,keys))<300:
        raise ValueError('record-scale widths only')
    return sum(map(height,keys))+(9**len(keys)).bit_length()


def path(keys,hit=None):
    # Search the retained indices with the same cached negative states.
    ks=sorted(set(keys))
    first=pos=height(ks[0])-1
    lo,hi=0,len(ks)
    probes=extra=0
    while lo<hi:
        m=(lo+hi)//2
        end=height(ks[m])
        extra+=end-pos
        probes+=1
        if hit is not None and hit<=ks[m]:
            hi=m
        else:
            lo=m+1
            pos=end
    return first,extra,probes


def rates(name,expect,h=None):
    data=rows(name)
    if h is not None:data=[r for r in data if int(r['h'])==h]
    assert len(data)==expect and all(r['check']=='next_step_equal' for r in data)
    return median(int(r['elapsed_ns'])/int(r['steps']) for r in data)*1e-9


def project():
    gmp=rows('interval_record')
    assert len(gmp)==8 and all(r['check']=='equal' for r in gmp)
    def sec(*columns):
        return median(sum(int(row[c+'_ns']) for c in columns) for row in gmp)*1e-9
    both=sec('combined')
    serial=sec('first_pair','second_pair')
    four=[FIRST,FIRST,SECOND,SECOND]
    screen=rows('paired_screen')[:32]
    ks=[int(r['k']) for r in screen]
    assert ks==list(range(22833364,22833396))
    full=[k for k in ks for _ in (0,1)]
    survivors=[]
    for r,k in zip(screen,ks):
        assert height(k)==int(r['h'])
        for sign,field in [(-1,'minus_factor'),(1,'plus_factor')]:
            d=int(r[field])
            if d:
                assert 1<d<=10**9 and (9*pow(2,height(k),d)+sign)%d==0
            else:survivors.append(k)
    assert len(survivors)==7
    result=[]
    def add(label,keys,seconds,model,interval=False):
        if interval:
            setup,extra,probes=path(keys)
        else:
            setup=probes=0
            extra=height(keys[0])-2
        steps=setup+extra
        result.append(dict(case=label,candidates=len(keys),bits=bits(keys),setup=setup,
                           steps=steps,probes=probes,rate_source=model,
                           seconds_per_step=seconds,days=seconds*steps/DAY,
                           years=seconds*steps/DAY/365.25))
    add('four_packed',four,both,'GMP measured',True)
    for k,c in [(FIRST,'first_pair'),(SECOND,'second_pair')]:
        add(c+'_GMP',[k,k],sec(c),'GMP measured')
        add(c+'_transform',[k,k],rates('interval_pair',6,height(k)),'multicore measured')
    add('lower_transform',[FIRST],rates('interval_transform',8),'multicore measured')
    for label,group in [('raw64',full),('screened7',survivors)]:
        for model,power in [('linear',0),('B log2 B',1)]:
            ratio=bits(group)/bits(four)*(log2(bits(group))/log2(bits(four)))**power
            add(label+'_'+str(power),group,both*ratio,model+' from four GMP',True)
            # An optimistic transfer of the two-neighbor kernel's cost per bit.
            # No such kernel for the multi-center product has been implemented.
            base=bits([FIRST,FIRST])
            ratio=bits(group)/base*(log2(bits(group))/log2(base))**power
            add(label+'_ideal_'+str(power),group,rates('interval_pair',6,height(FIRST))*ratio,
                model+' hypothetical from two multicore',True)
    return result,serial


if __name__=='__main__':
    cases,serial=project()
    with (OUT/'interval_projection.csv').open('w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=list(cases[0]))
        out.writeheader()
        out.writerows(cases)
    print('Two pairs serially, median seconds per round',serial)
    for case in cases:
        print(case['case'],case['bits'],case['steps'],case['seconds_per_step'],case['days'],case['years'])
