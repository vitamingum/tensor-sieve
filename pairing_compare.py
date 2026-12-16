"""Compare the point proof with an ordinary common-base Lucas test."""
from math import gcd,prod
from time import perf_counter_ns
from statistics import median
from pairing_check import check
from pairing_witness import parameters
from split_orders import verify
from endpoint_study import read
from jump_study import write


def lucas(N,ps,b):
    c=prod(ps)
    t=pow(b,(N-1)//c,N)
    return pow(t,c,N)==1 and all(gcd(pow(t,c//p,N)-1,N)==1 for p in ps)


def shared(N,ps,F,b):
    w=pow(b,(N-1)//F,N)
    return {p:pow(w,F//p**e,N) for p,e in ps.items()}


def comparison():
    rows=[]
    for r in read('pairing_certificates'):
        x,h,a,u=(int(r[k]) for k in ('x','h','a','u'))
        ps,N,m,F=parameters(x,h)
        if len(ps)!=10:continue
        b=next(i for i in range(2,4096) if lucas(N,ps,i))
        for rep in range(8):
            funcs=[('lucas',lambda:lucas(N,ps,b)),('raw',lambda:check(x,h,a,False)),
                   ('shared',lambda:shared(N,ps,F,b)),('projected',lambda:check(x,h,u))]
            row=dict(x=x,h=h,a=a,b=b,rep=rep)
            elapsed={}
            for label,fn in funcs[rep%4:]+funcs[:rep%4]:
                t=perf_counter_ns()
                out=fn()
                elapsed[label]=perf_counter_ns()-t
                if label=='shared':out=verify(x,h,out)
                if not out:raise ArithmeticError(label)
            for label,fn in funcs:row[label+'_ns']=elapsed[label]
            rows.append(row)
        print(x,h,b,[round(median(row[k+'_ns'] for row in rows[-8:])/1e6,3)
                      for k in ('lucas','raw','shared','projected')],flush=True)
    write('pairing_compare',rows)


if __name__=='__main__':comparison()
