"""Correctness and matched timings on earlier controls. No large primality claim."""
from itertools import islice
from math import prod
from statistics import median
from time import perf_counter_ns
import elliptic_tensor as et
from endpoint_study import read
from jump_study import write
from pairing_witness import parameters,generate,seeds,symbol
from pairing_check import check,basis
from pairing_compare import lucas,shared
from split_orders import verify,BASE,H


def controls():
    rows=[]
    for r in read('pairing_controls'):
        x,h,a,p=[int(r[k]) for k in ('x','h','first','prime')]
        ps,N,m,F=parameters(x,h)
        first=next(et.plus_seeds(x,h))
        # On every input check the first attempt against a different curve model.
        ok=et.check(x,h,first,plus=True)
        if check(x,h,m*first,False)!=ok:raise ArithmeticError('coordinate map')
        if et.check(x,h,a)!=bool(int(r['first_ok'])):raise ArithmeticError('original')
        hit=0
        for j,b in enumerate(islice(et.plus_seeds(x,h),12),1):
            if et.check(x,h,b,plus=True):
                hit=b
                break
        if bool(hit)!=bool(p):raise ArithmeticError((x,h,'controls'))
        if hit:
            xy,W,ws=et.generate(x,h,hit,True)
            if not verify(x,h,ws):raise ArithmeticError('split-order verification')
            u=xy[0]*pow(hit**3+hit,-1,N)%N
            if not et.check(x,h,u,True,True):raise ArithmeticError('coordinate')
        rows.append(dict(x=x,h=h,prime=p,first=first,first_ok=int(ok),hit=hit,attempt=j if hit else 0))
    print('controls',len(rows),sum(r['first_ok'] for r in rows),sum(bool(r['hit']) for r in rows),flush=True)
    write('elliptic_controls',rows)
    rec=[]
    for a in islice(et.plus_seeds(BASE,H),8):
        d=a**3+a
        rec.append(dict(a=a,d=d,X=d*a,Y=d*d,chi_a=symbol(a,BASE,H),chi_d=symbol(d,BASE,H)))
    write('elliptic_seeds',rec)
    return rows


def timing(rows):
    data=[]
    for r in read('pairing_compare'):
        x,h,a,b,rep=[int(r[k]) for k in ('x','h','a','b','rep')]
        if rep:continue
        ps,N,m,F=parameters(x,h)
        k=m//prod(ps)
        s=next(t['hit'] for t in rows if (t['x'],t['h'])==(x,h))
        reference=generate(x,h,a)
        new_ref=et.generate(x,h,s,True)
        def ladder_only():
            B=et.ladder(k,(a,1),N)[0]
            return basis(N,prod(ps),ps,B)
        def tree_only():
            from pairing_check import xmul
            return et.tree_check(xmul(k,(a,1),N),ps,N,False)
        work=[('old',lambda:check(x,h,a,False)),('ladder',ladder_only),('tree',tree_only),
              ('minus',lambda:et.check(x,h,a)),('plus',lambda:et.check(x,h,s,plus=True)),
              ('lucas',lambda:lucas(N,ps,b)),('old_pair',lambda:generate(x,h,a)),
              ('minus_pair',lambda:et.generate(x,h,a)),('plus_pair',lambda:et.generate(x,h,s,True)),
              ('common',lambda:shared(N,ps,F,b))]
        for i in range(len(work)):
            elapsed={}
            for label,fn in work[i:]+work[:i]:
                t=perf_counter_ns()
                out=fn()
                elapsed[label]=perf_counter_ns()-t
                if label.endswith('_pair'):
                    if out!=(new_ref if label=='plus_pair' else reference):raise ArithmeticError('pair')
                elif label=='common':
                    if not verify(x,h,out):raise ArithmeticError(label)
                elif out is not True:raise ArithmeticError(label)
            row=dict(x=x,h=h,a=a,plus_seed=s,b=b,bits=N.bit_length(),rep=i)
            for name,_ in work:row[name+'_ns']=elapsed[name]
            data.append(row)
        print(x,[round(median(t[n+'_ns'] for t in data[-len(work):])/1e6,3) for n,_ in work],flush=True)
    write('elliptic_times',data)


if __name__=='__main__':timing(controls())
