"""Reproduce small tests, including a search across all possible traces of M23."""
import csv
from math import isqrt
from pathlib import Path
from short_trace import depth, generate, verify, expand, steps


def audit():
    folder=Path('results')
    folder.mkdir(exist_ok=True)
    with (folder/'short_trace.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['p','h','generation_steps','verification_steps','trace','accepted',
                    'distinct_tensor_entries','allowed_divisor_candidates','divisors_found'])
        for p in range(13,108,2):
            if any(p%d==0 for d in range(3,isqrt(p)+1,2)):continue
            n=(1<<p)-1
            h=depth(p)
            t=generate(p)
            passed=verify(p,t)
            size=''
            if h<=17:
                top,size=expand(p,t)
                assert passed==(top==(n-1,0))
                if passed:assert size==1<<h
            assert passed==(steps(4,p-2,n)==0)
            H=1<<h
            # Brute-force the two congruence classes without assuming the theorem.
            tested=found=0
            for sign in (-1,1):
                upper=(isqrt(n)-sign)//H
                tested+=upper
                for a in range(1,upper+1):
                    found+=int(n%(a*H+sign)==0)
            assert not found
            w.writerow([p,h,p-h,h-2,t,int(passed),size,tested,found])
    n=(1<<23)-1
    count=depth(23)-2
    accepted=sum(steps(t,count,n)==0 for t in range(n))
    assert depth(23)-2==5 and not accepted
    with (folder/'short_trace_boundary.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['p','depth','traces_examined','accepted','example_accepted'])
        for h in (3,4):
            traces=[t for t in range(2047) if steps(t,h-2,2047)==0]
            w.writerow([11,h,2047,len(traces),min(traces,default='')])
        w.writerow([23,depth(23),n,accepted,''])


if __name__=='__main__':audit()
