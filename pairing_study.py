"""Reproducible witness experiments. No record-width point multiplication."""
from collections import Counter
from itertools import islice
from statistics import median
from time import perf_counter_ns
from pairing_witness import generate,parameters,point,seeds,symbol,worker
from pairing_check import check,xmul
from split_orders import BASE,H,small,check_one,verify,orders
from jump_study import write
from endpoint_study import read


def controls():
    summary=[]; certs=[]; parts=[]
    for row in read('split_controls'):
        x,h,prime=map(int,(row['x'],row['h'],row['prime']))
        shape,N,m,F=parameters(x,h)
        first=next(seeds(x,h))
        short=check(x,h,first,False)
        # Fixed limit on every input, regardless of the reference result.
        z=None
        for attempt,a in enumerate(islice(seeds(x,h),12),1):
            try:xy,w,ws=generate(x,h,a)
            except (ValueError,ArithmeticError):continue
            if verify(x,h,ws):
                z=(attempt,a,xy,w,ws)
                break
        if bool(z)!=prime or (short and not prime):raise ArithmeticError((x,h,'reference mismatch'))
        summary.append(dict(x=x,h=h,prime=prime,first=first,first_ok=int(short),attempt=attempt if z else 0))
        if not z:continue
        attempt,a,(X,Y),w,ws=z
        if short!=(attempt==1):raise ArithmeticError('first seed')
        d=a**3-a
        u=X*pow(d,-1,N)%N
        U,V=xmul(m//F,(a,1),N)
        if (u*V-U)%N or not check(x,h,u) or not check(x,h,a,False):raise ArithmeticError('point certificate')
        certs.append(dict(x=x,h=h,a=a,u=u,F=F,W=w))
        for p,e in shape.items():
            direct=worker(x,h,a,p)
            if direct!=ws[p]:raise ArithmeticError('projection')
            parts.append(dict(x=x,h=h,p=p,e=e,w=direct))
    print('controls',len(summary),len(certs),len(parts),Counter(r['attempt'] for r in summary),flush=True)
    write('pairing_controls',summary)
    write('pairing_certificates',certs)
    write('pairing_workers',parts)


def fresh():
    # Disjoint from all earlier split controls. Try the first three valid seeds.
    rows=[]
    for h in (4,8,16):
        for x in range(516,1540,6):
            r,_=small(x,h)
            N=x**(4*h)+1
            e=orders(x,h)[3]
            attempt=a=w=0
            for j,seed in enumerate(islice(seeds(x,h,two=False),3),1):
                try:v=worker(x,h,seed)
                except (ValueError,ArithmeticError):continue
                if check_one(N,3,e,v):
                    attempt,a,w=j,seed,v
                    break
            rows.append(dict(x=x,h=h,prime=r['prime'],failure=r['fermat_failure'],e=e,
                             attempt=attempt,a=a,w=w))
    print('fresh 3',len(rows),Counter((r['prime'],r['attempt']) for r in rows),flush=True)
    write('pairing_three',rows)


def record():
    rows=[]
    for a in islice(seeds(BASE,H),8):
        d,S=point(a)
        rows.append(dict(a=a,d=d,X=S[0],Y=S[1],chi_a=symbol(a,BASE,H),chi_d=symbol(d,BASE,H)))
    write('pairing_record',rows)
    print('seeds',rows[:2],flush=True)


def timings():
    # Reuse known successful inputs for both methods. Verification excluded
    # for scalar producers and included for checks based on one coordinate.
    data=[]
    conventional={}
    for r in read('split_proofs'):
        x,h,p=map(int,(r['x'],r['h'],r['p']))
        conventional.setdefault((x,h),{})[p]=int(r['base'])
    for r in read('pairing_certificates'):
        x,h,a,u=map(int,(r['x'],r['h'],r['a'],r['u']))
        shape,N,m,F=parameters(x,h)
        if len(shape)!=10:continue
        bases=conventional[x,h]
        def old():return {p:pow(bases[p],(N-1)//p**e,N) for p,e in shape.items()}
        def new():return generate(x,h,a)[2]
        def old3():return pow(bases[3],(N-1)//3**shape[3],N)
        def new3():return worker(x,h,a)
        def project():
            A,B=xmul(m//F,(a,1),N)
            return A*pow(B,-1,N)%N
        work=[('old',old),('pair',new),('old3',old3),('pair3',new3),
              ('project',project),('check',lambda:check(x,h,u)),('raw',lambda:check(x,h,a,False))]
        times={label:[] for label,_ in work}
        for rep in range(7):
            for label,fn in work[rep:]+work[:rep]:
                t=perf_counter_ns()
                out=fn()
                times[label].append(perf_counter_ns()-t)
                if label in ('old','pair'):ok=verify(x,h,out)
                elif label in ('old3','pair3'):ok=check_one(N,3,shape[3],out)
                elif label=='project':ok=out==u
                else:ok=out
                if not ok:raise ArithmeticError(label)
        print('timing ms',x,{k:round(median(v)/1e6,3) for k,v in times.items()},flush=True)
        for rep in range(7):data.append(dict(x=x,h=h,bits=N.bit_length(),rep=rep,
                         **{k+'_ns':v[rep] for k,v in times.items()}))
    write('pairing_times',data)


if __name__=='__main__':
    record()
    controls()
    fresh()
    timings()
