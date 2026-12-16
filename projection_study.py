"""Compare the downward tensor map and the earlier constructions on equal inputs."""
import csv
from statistics import median
from time import perf_counter_ns
from rank_two import construct, depth, fold
from tensor_witness import lift
from double import iterate

def study():
    for n in (31,61,127,521,607,1279):
        s=depth(n)
        N=(1<<n)-1
        methods={
            'up':lambda:lift(n).a,
            'down':lambda:construct(n,10).a,
            'down4':lambda:construct(n,4).a,
            'prefix':lambda:fold(4,n,n-2-s),
            'prefix10':lambda:fold(10,n,n-2-s)
        }
        samples={k:[] for k in methods}
        values={}
        for rep in range(5):
            keys=list(methods)
            for key in keys[rep:]+keys[:rep]:
                run=methods[key]
                # Amortize timer overhead at the smallest sizes.
                repeats=1 if key=='up' else max(1,20000//n)
                begin=perf_counter_ns()
                for _ in range(repeats):
                    a=run()
                ns=(perf_counter_ns()-begin)/repeats
                if iterate(a,s,N) or values.setdefault(key,a)!=a:
                    raise ArithmeticError((n,key))
                samples[key].append(round(ns))
        if values['prefix']!=values['down4'] or values['prefix10']!=values['down']:
            raise ArithmeticError('mismatched trace')
        for key,times in samples.items():
            yield [n,s,key,hex(values[key]),*times,median(times)]


if __name__=='__main__':
    import sys
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['n','s','method','a','ns1','ns2','ns3','ns4','ns5','median_ns'])
    out.writerows(study())
