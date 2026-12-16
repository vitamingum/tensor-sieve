"""Saved checkpoints and timings. Uses the exact GMP backend from tools/build_cpu.sh."""
from pathlib import Path
from time import perf_counter_ns
import csv
csv.field_size_limit(1<<22)
from guarded_order import (Group,Plan,checkpoints,compact,payload,parse_compact,
                           verify_raw,verify_compact)

# Inputs are known primes, each checked by ordinary Proth or Lucas-Lehmer.
CASES=[(521,0,2),(616,7,2),(1279,0,3),(1804,7,3),(6614,7,4),(9689,0,4),
       (13496,7,4),(19937,0,5),(22386,7,5),(54486,7,5),(44497,0,5),(88066,7,5)]
ROOT=Path(__file__).resolve().parent


def run(folder,cases=CASES,reps=3):
    folder.mkdir(exist_ok=True,parents=True)
    with (folder/'order_time.csv').open('w') as f,(folder/'order_proofs.csv').open('w') as pf:
        w=csv.writer(f,lineterminator='\n')
        pw=csv.writer(pf,lineterminator='\n')
        pw.writerow('n k rounds bits compact_hex'.split())
        w.writerow('n k rounds bits rep prefix guard raw_bytes compact_bytes direct_ns tree_ns pack_ns rawcheck_ns compactcheck_ns'.split())
        for n,k,r in cases:
            g=Group(n,k,True)
            plan=Plan(r)
            def timed(op):
                start=perf_counter_ns()
                val=op()
                return perf_counter_ns()-start,val
            for rep in range(reps):
                if rep%2==0:
                    direct,ok=timed(g.direct)
                tree,raw=timed(lambda:checkpoints(g,plan))
                pack,short=timed(lambda:compact(g,plan,raw))
                data=payload(g,short)
                if rep==0:
                    first=data
                    pw.writerow([n,k,r,plan.bits,data.hex()])
                    pf.flush()
                if first!=data:
                    raise ArithmeticError('divergent compact proof')
                if rep%2:
                    direct,ok=timed(g.direct)
                checks=[lambda:verify_raw(g,plan,raw),lambda:verify_compact(g,plan,parse_compact(g,plan,data))]
                ts=[0,0]
                for i in [rep%2,1-rep%2]:
                    ts[i],passed=timed(checks[i])
                    if not passed or not ok:
                        raise ArithmeticError((n,k,i))
                w.writerow([n,k,r,plan.bits,rep,plan.prefix(n),plan.guard,len(raw)*g.size,len(data),direct,tree,pack,*ts])
                f.flush()
                print(n,k,rep,round(direct/1e9,4),round(direct/ts[0],2),round(direct/ts[1],2),flush=True)


def replay(folder,native):
    with (folder/'order_proofs.csv').open() as f:
        rows=list(csv.DictReader(f))
    if [(int(r['n']),int(r['k']),int(r['rounds'])) for r in rows]!=CASES:
        raise ArithmeticError('fixture coverage')
    for row in rows:
        n,k,r,b=map(int,(row[a] for a in ['n','k','rounds','bits']))
        plan=Plan(r,b)
        g=Group(n,k,native)
        proof=parse_compact(g,plan,bytes.fromhex(row['compact_hex']))
        if b!=144 or not verify_compact(g,plan,proof):
            raise ArithmeticError((n,k))
        print('verified compact transcript',n,k,flush=True)


if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mode',choices=['run','replay','reference'])
    cli.add_argument('folder',nargs='?',type=Path,default=ROOT/'results')
    args=cli.parse_args()
    if args.mode=='run':
        run(args.folder)
    else:
        replay(args.folder,args.mode=='replay')
