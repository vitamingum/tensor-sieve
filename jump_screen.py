"""Frozen comparison on the first 512 sieved k values at n=4093."""
from math import gcd
from time import perf_counter_ns
from proth_batch import primes
from twin_tensor import trace
from jump_study import E,J,jump,write

def survivors(n=4093):
    ps=tuple(primes(10000))
    tab=tuple((p,pow(2,n,p)) for p in ps)
    for i in range(100000):
        k=9+462*i
        if all((k*t-1)%p for p,t in tab):
            yield k


def study():
    from itertools import islice
    rows=[]
    n=4093
    for i,k in enumerate(islice(survivors(n),512)):
        N=(k<<n)-1
        def lucas():
            start=perf_counter_ns()
            w=trace(k,9,N)
            g=gcd(N,trace(E,w,N)-2)
            return g,w,perf_counter_ns()-start
        def pm1():
            start=perf_counter_ns()
            p=gcd(N,pow(3,E,N)-1)
            return p,perf_counter_ns()-start
        if i%2:
            g,w,t=lucas()
            p,u=pm1()
        else:
            p,u=pm1()
            g,w,t=lucas()
        start=perf_counter_ns()
        x=jump(w,J,E,g)[1] if g>1 else -1
        elapsed=perf_counter_ns()-start
        if g==N or p==N:raise ArithmeticError('full support')
        rows.append(dict(n=n,k=k,g=g,pm1=p,rung_mod_g=x,lucas_ns=t,pm1_ns=u,query_ns=elapsed))
    write('jump_screen',rows)
    for subset in (rows,[a for a in rows if a['pm1']==1]):
        print(len(subset),sum(a['g']>1 for a in subset),sum(a['pm1']>1 for a in subset),
              sum(a['lucas_ns'] for a in subset)/1e9,sum(a['pm1_ns'] for a in subset)/1e9)

def avoided():
    from endpoint_study import read
    from twin_tensor import iterate
    rows=[]
    for a in read('jump_screen'):
        if int(a['pm1'])!=1 or int(a['g'])<=1:continue
        n,k=int(a['n']),int(a['k'])
        N=(k<<n)-1
        t=perf_counter_ns()
        x=iterate(trace(k,9,N),n-2,N)
        elapsed=perf_counter_ns()-t
        if x==0:raise ArithmeticError('lost prime')
        rows.append(dict(n=n,k=k,full_ns=elapsed,low=x%2**64))
    write('jump_avoided',rows)
    print("seconds avoided",sum(r['full_ns'] for r in rows)/1e9)

def controls():
    from endpoint_study import read
    from math import lcm
    rows=[]
    wider=lcm(*range(1,301))
    for a in read('jump_screen'):
        n,k,g,pm=map(int,(a['n'],a['k'],a['g'],a['pm1']))
        N=(k<<n)-1
        t=perf_counter_ns()
        pk=gcd(N,pow(3,k*E,N)-1)
        s=perf_counter_ns()
        wide=gcd(N,pow(3,wider,N)-1)
        end=perf_counter_ns()
        if pk==N or wide==N:raise ArithmeticError
        rows.append(dict(k=k,g=g,pm1=pm,pk=pk,wide=wide,pk_ns=s-t,wide_ns=end-s))
    write('jump_compare',rows)
    for col in ['pk','wide']:
        print(col,sum(r[col]>1 for r in rows),sum(r[col]==1 and r['g']>1 for r in rows),
              sum(r[col+'_ns'] for r in rows)/1e9)
    print("unique",sum(r['wide']==1 and r['pk']==1 and r['g']>1 for r in rows))


if __name__=='__main__':
    study()
    avoided()
    controls()
