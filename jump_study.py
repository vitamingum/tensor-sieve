"""Direct access to order-restricted parts and rank checks in the candidate ring."""
from collections import Counter
from math import gcd,lcm
from pathlib import Path
import csv
from study_twin import jacobi
from twin_tensor import trace,iterate
from endpoint_study import read
from quarter_proth import bound

OUT=Path(__file__).resolve().parent/'results'
RECORD=136279843
J=RECORD//2
E=lcm(*range(1,129))


def write(name,rows):
    with (OUT/(name+'.csv')).open('w',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def jump(w,j,E,G):
    """Return the ordinary exponent reduction, its corrected value and an exact control."""
    if j<0 or E<=0 or G<=1 or trace(E,w,G)!=2%G:
        raise ValueError("missing order certificate")
    t=pow(2,j,E*G)
    k,r=divmod(t,E)
    a=trace(r,w,G)
    b=trace(E+r,w,G)
    x=(a+k*(b-a))%G
    if x!=trace(t,w,G):
        raise ArithmeticError("nilpotent correction failed")
    return a,x


def local_case(n,k,small,prime):
    N=(k<<n)-1
    w=trace(k,9,N)
    g=gcd(N,trace(E,w,N)-2)
    pm=gcd(N,pow(3,E,N)-1)
    naive=x=control=-1
    if g>1:
        naive,x=jump(w,J,E,g)
        _,control=jump(w,n-2,E,g)
        if control!=iterate(w,n-2,g):
            raise ArithmeticError("candidate rung disagreement")
    if prime and g>1:
        raise ArithmeticError("prime lost")
    return dict(n=n,k=k,prime=prime,small=small,g=g,pm1=pm,
                naive=naive,jump=x,terminal_mod_g=control)


def summarize(rows):
    def measure(block):
        return (len(block),sum(d['g']>1 for d in block),sum(d['pm1']>1 for d in block),
                sum(d['g']>1 and d['pm1']==1 for d in block),sum(d['naive']!=d['jump'] for d in block))
    print("rows, Lucas, base 3, added, correction",measure(rows))
    print("after 10000",measure([d for d in rows if not d['small']]))
    print("corrections",[d for d in rows if d['naive']!=d['jump']][:4])


def mask_parameters():
    """Use only small numbers for the Jacobi test of the second branch."""
    n=RECORD
    a,b=-83778,346030080
    y=a-b
    # N is -1 mod 8. For odd positive t, reciprocity gives (t/N).
    def small_symbol(t):
        if t<=0:raise ValueError
        while not t%2:t//=2
        return (-1 if t%4==3 else 1)*jacobi((9*pow(2,n,t)-1)%t,t)
    lam=bound(n,4)
    return a+b,y,small_symbol(y*y-4),gcd(b,9*pow(2,n,b)-1),lam.r


def multiply(a,b,N):
    d=len(a)
    out=[0]*d
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[(i+j)%d]+=x*y
    return [x%N for x in out]


def norm(a,N):
    """Determinant on (Z/N)[T]/(T^D-1) by relative norms at T and -T."""
    while len(a)>1:
        if len(a)%2:raise ValueError
        u,v=a[0::2],a[1::2]
        p,q=multiply(u,u,N),multiply(v,v,N)
        a=[(x-q[i-1])%N for i,x in enumerate(p)]
    return a[0]


def tensor_case(n,k,a,b,D,start):
    N=(k<<n)-1
    if D<2 or D&(D-1) or start<D.bit_length() or start>=n-2:raise ValueError
    y=[a%N,b%N]+[0]*(D-2)
    plus=(a+b)%N
    minus=(a-b)%N
    losses=[]
    for j in range(n-1):
        if sum(y)%N!=plus or (sum(y[::2])-sum(y[1::2]))%N!=minus:
            raise ArithmeticError("evaluation")
        if j>=start:
            d=gcd(norm(y,N),N)
            if d!=1:losses.append(j)
            if j<n-2 and d!=1:raise ArithmeticError("premature defect")
            if j==n-2:
                if d!=(N if plus==0 else 1):raise ArithmeticError("wrong endpoint")
                if plus==0:
                    # Remove the T=1 zero by adding the projector to that line.
                    repaired=[(v+pow(D,-1,N))%N for v in y]
                    if gcd(norm(repaired,N),N)!=1:raise ArithmeticError("defect above one")
                return dict(n=n,k=k,D=D,a=a,b=b,start=start,checks=n-1-start,
                            first=losses[0] if losses else -1,prime=int(plus==0))
        y=multiply(y,y,N)
        y[0]=(y[0]-2)%N
        plus,minus=(plus*plus-2)%N,(minus*minus-2)%N


def rank_audit():
    rows=[]
    for row in read('rung_bisection'):
        k=int(row['k'])
        n=int(row['r'])+2
        N=(k<<n)-1
        w=trace(k,9,N)
        a=(w+2)*pow(2,-1,N)%N
        b=(w-a)%N
        # Start late enough to use just the elementary cofactor size argument.
        start=(N.bit_length()+1)//2
        if N>=(2**(start+1)-1)**2:raise ArithmeticError
        rec=tensor_case(n,k,a,b,4,start)
        if rec['prime']!=int(row['prime']):raise ArithmeticError
        rows.append(rec)
    rows.append(tensor_case(343,9,6207678,339738624,16,bound(343,4).r-1))
    print("tensor tests",len(rows),sum(r['checks'] for r in rows),Counter(r['prime'] for r in rows))
    write('jump_rank',rows)


if __name__=='__main__':
    print(mask_parameters())
    rows=[local_case(int(t['r'])+2,int(t['k']),int(t['small']),int(t['prime']))
          for t in read('rung_bisection')]
    summarize(rows)
    write('jump_local',rows)
    rank_audit()
