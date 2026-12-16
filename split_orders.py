"""Independent prime-power certificates for x^(4h)+1. No large powers from a seed here."""
from math import gcd,isqrt
from collections import Counter
from gfn_audit import digits,progression
from jump_study import write

BASE=6469693230
H=1<<20


def factors(x):
    fs={}
    p=2
    while p*p<=x:
        while x%p==0:
            fs[p]=fs.get(p,0)+1
            x//=p
        p+=1 if p==2 else 2
    if x>1:fs[x]=1
    return fs


def orders(x,h):
    if h<3 or x<2 or x%2:raise ValueError('require h >= 3 and even x >= 2')
    fs=factors(x)
    if all(h*m%3==0 for m in fs.values()):raise ValueError('cube exception')
    return {p:h*m+1 for p,m in fs.items()}


def geometric(v,p,N):
    # 1 + v + ... + v^(p-1), computed with p-2 products.
    s=(1+v)%N
    for _ in range(2,p):s=(1+s*v)%N
    return s


def check_one(N,p,e,w):
    v=pow(w,p**(e-1),N)
    return geometric(v,p,N)==0


def verify(x,h,ws):
    shape=orders(x,h)
    if ws.keys()!=shape.keys():return False
    N=x**(4*h)+1
    return all(check_one(N,p,e,ws[p]) for p,e in shape.items())


def small(x,h):
    # Independent reference: Fermat failure or full Lucas order coverage of N-1.
    shape=orders(x,h)
    if x.bit_length()*4*h>4096:raise ValueError('small examples only')
    N=x**(4*h)+1
    bases={}
    failure=None
    for a in range(2,500):
        if pow(a,N-1,N)!=1:
            failure=a
            break
        for p in shape.keys()-bases.keys():
            if gcd(pow(a,(N-1)//p,N)-1,N)==1:bases[p]=a
        if len(bases)==len(shape):break
    if failure is None and len(bases)!=len(shape):raise ArithmeticError('unclassified')
    # These powers produce witnesses conventionally and are expensive.
    rows=[]
    for p,e in shape.items():
        a=bases.get(p,failure)
        w=pow(a,(N-1)//p**e,N)
        rows.append(dict(x=x,h=h,p=p,e=e,base=a,w=w,passed=int(check_one(N,p,e,w))))
    ok=verify(x,h,{r['p']:r['w'] for r in rows})
    if ok!=(failure is None):raise ArithmeticError('classification')
    return dict(x=x,h=h,bits=N.bit_length(),lanes=len(shape),prime=int(ok),fermat_failure=failure or 0),rows


def campaign():
    cases=[]; proof=[]
    for h in (4,8):
        for x in range(2,514,2):
            if all(m%3==0 for m in factors(x).values()):continue
            sample,rows=small(x,h)
            cases.append(sample)
            if sample['prime']:proof.extend(rows)
    # Deliberately chosen positive controls plus two fixed controls.
    for h,k in [(4,1),(4,198),(4,374),(8,1),(8,78),(8,84),(8,187),(8,345)]:
        sample,rows=small(k*BASE,h)
        cases.append(sample)
        if sample['prime']:proof.extend(rows)
    return cases,proof


def trial_divisors(limit=200):
    # Scan all possible d=1 mod cT up to sqrt(N) for T divisible by rad(T)^3.
    rows=[]
    for c in (2,6,10,14,30):
        for i in range(1,limit+1):
            if any(c%p for p in factors(i)):continue
            T=c**3*i
            N=T**4+1
            F=c*T
            count=(isqrt(N)-1)//F
            hits=[j for j in range(1,count+1) if N%(1+j*F)==0]
            cube=all(e%3==0 for e in factors(T).values())
            if bool(hits)!=cube:raise ArithmeticError('divisor exclusion')
            rows.append(dict(c=c,T=T,count=count,cube=int(cube),hits=len(hits)))
    return rows


def workload(x=BASE,h=H,width=10):
    rows=[]
    for p,e in orders(x,h).items():
        exponent_bits=(p**(e-1)).bit_length()
        # Bound for fixed windows with a full table, plus geometric sum.
        total=(1<<width)-2+exponent_bits+(exponent_bits+width-1)//width+p-2
        if p==2:total=e-1
        rows.append(dict(x=x,h=h,p=p,e=e,exponent_bits=exponent_bits,mul_bound=total))
    return rows


def main():
    cases,proof=campaign()
    print('cases',Counter((r['lanes']==10,r['prime']) for r in cases),len(proof),flush=True)
    write('split_controls',cases)
    write('split_proofs',proof)
    ds=trial_divisors()
    print('divisor scans',len(ds),sum(r['count'] for r in ds),sum(r['cube'] for r in ds),flush=True)
    write('split_divisors',ds)
    qs=progression()
    data=[]
    for x in (BASE,49<<27):
        entries=workload(x)
        data.extend(entries)
        print(x,digits(x),len(qs),[q for q in qs if pow(x,4*H,q)==q-1])
        print('products per longest lane',max(t['mul_bound'] for t in entries),'total',sum(t['mul_bound'] for t in entries))
    write('split_work',data)


if __name__=='__main__':main()
