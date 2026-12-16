"""Batch q-local arithmetic on t_i=(6i+1)2^n+1 with n even.
The record-sized scan constructs no t_i. No network or assignments.
"""
from array import array
import csv
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
from time import perf_counter

N_EXP=136_279_842
COUNT=1<<20
BOUND=1_000_000


def primes(bound):
    a=bytearray([1])*(bound+1)
    for p in range(2,isqrt(bound)+1):
        if a[p]:
            a[p*p::p]=bytes(1+(bound-p*p)//p)
    return (p for p in range(2,bound+1) if a[p])


def digit_count(n,k):
    with localcontext() as ctx:
        ctx.prec=60
        x=n*Decimal(2).log10()+Decimal(k).log10()
        # Only used for the record interval. Adding 1 cannot change the floor here.
        if n<256 or min(x-int(x),int(x)+1-x)<Decimal('1e-40'):
            raise ArithmeticError("near digit boundary or small n")
        return int(x)+1


def layers(n,count,q):
    """All nonempty q^e layers of the local deficit. Starts at i=1."""
    Q=q
    while True:
        start=(-(1+pow(2,-n,Q))*pow(6,-1,Q))%Q or Q
        if start>count:
            return
        yield Q,start,(count-start)//Q+1
        Q*=q


def deficit(n,count,q):
    return sum((Fraction((q-1)*hits,Q) for Q,_,hits in layers(n,count,q)),Fraction())


def check_interval(n,count,bound):
    if (n<4 or n%2 or count<1 or (6*count+1).bit_length()>n or
        not 5<=bound<2**32 or bound.bit_length()>n):
        raise ValueError("need even n, nonempty Proth interval and proper small factors")


def profile(n,count,bound,out=None):
    """Write compressed progressions giving every q-hit. Retain least factors."""
    check_interval(n,count,bound)
    least=array('I',[0])*(count+1)
    rows=0
    for q in primes(bound):
        if q<5:
            continue
        for Q,start,hits in layers(n,count,q):
            if out is not None:
                out.writerow([q,Q,start,hits])
            rows+=1
            if Q==q:
                for i in range(start,count+1,q):
                    if not least[i]:
                        least[i]=q
    return least,rows


def ordinary(n,count,bound):
    """Ordinary fixed-n sieve baseline with the same least-divisor output."""
    check_interval(n,count,bound)
    least=array('I',[0])*(count+1)
    for q in primes(bound):
        if q>=5:
            start=(-(1+pow(2,-n,q))*pow(6,-1,q))%q or q
            for i in range(start,count+1,q):
                if not least[i]:
                    least[i]=q
    return least


def verify(path,n=N_EXP,count=COUNT,bound=BOUND):
    """Check every archived progression by forward powers, including completeness."""
    check_interval(n,count,bound)
    least=array('I',[0])*(count+1)
    with Path(path).open() as f:
        it=csv.reader(f)
        if next(it)!=['q','Q','first_i','hits']:
            raise ValueError('bad profile header')
        for q in primes(bound):
            if q<5:
                continue
            Q=q
            while True:
                # Solve c*i+d=0 modulo Q independently of inverse powering.
                d=pow(2,n,Q)
                expected=(-(d+1)*pow(6*d,-1,Q))%Q or Q
                if expected>count:
                    break
                p,m,a,hits=map(int,next(it))
                if (p,m,a)!=(q,Q,expected) or ((6*a+1)*d+1)%Q or not (a+(hits-1)*Q<=count<a+hits*Q):
                    raise ArithmeticError((p,m,a,hits))
                if Q==q:
                    for i in range(a,count+1,q):
                        if least[i]==0:
                            least[i]=q
                Q*=q
        if next(it,None) is not None:
            raise ArithmeticError("extra rows")
    return least


def depth(n,k):
    """Sufficient order 2^r, using the strict inequality t < 2^(3r)."""
    r=(n+k.bit_length()+2)//3
    if n<4 or n%2 or k<=0 or k%6!=1 or 2*r>n:
        raise ValueError("outside short test conditions")
    return r


def witness(n,k):
    """Reference producer. Exactly n-r squarings following 3^k."""
    r=depth(n,k)
    if n>100_000:
        raise ValueError('small fixtures only')
    t=(k<<n)+1
    a=pow(3,k,t)
    for _ in range(n-r):
        a=a*a%t
    return a


def verify_witness(n,k,a):
    """A True result proves primality. False alone is inconclusive."""
    r=depth(n,k)
    if n>100_000:
        raise ValueError('small fixtures only')
    t=(k<<n)+1
    return gcd(pow(a,1<<(r-1),t)+1,t)>1


def control_checks():
    """Independent primality reference by full trial division on small cases."""
    for n in (8,10,12,14,16,18,20,22,24):
        top=min(512,((1<<(n//2))-2)//6)
        qs=list(primes(isqrt(((6*top+1)<<n)+1)))
        hits=0
        for i in range(1,top+1):
            k=6*i+1
            t=(k<<n)+1
            ref=all(t%q for q in qs if q*q<=t)
            a=witness(n,k)
            if verify_witness(n,k,a)!=ref or (pow(3,(t-1)//2,t)==t-1)!=ref:
                raise ArithmeticError((n,k))
            hits+=ref
        yield n,top,hits,top-hits


def run(folder):
    folder.mkdir(exist_ok=True,parents=True)
    n,count,bound=N_EXP,COUNT,BOUND
    path=folder/'proth_profile.csv'
    with path.open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['q','Q','first_i','hits'])
        least,rows=profile(n,count,bound,w)
    if verify(path)!=least:
        raise ArithmeticError('profile verification')
    with (folder/'proth_small.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['n','total','prime','composite'])
        w.writerows(control_checks())
    with (folder/'proth_time.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['repeat','ordinary_s','profile_s'])
        for r in range(4):
            times=[0,0]
            for i in (r%2,1-r%2):
                start=perf_counter()
                ans=ordinary(n,count,bound) if i==0 else profile(n,count,bound)[0]
                times[i]=perf_counter()-start
                if ans!=least:
                    raise ArithmeticError('sieve mismatch')
            w.writerow([r,*times])
    survivors=least.count(0)-1
    print(count-survivors,'certified composites,',survivors,'unresolved,',rows,'rows')
    print('digits',*[digit_count(n,k) for k in [7,6*count+1]])
    print('r',*[depth(n,k) for k in [7,6*count+1]])
    print('profile SHA-256',sha256(path.read_bytes()).hexdigest())
    print('first survivors',[(i,6*i+1) for i in range(1,200) if not least[i]][:6])


if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path)
    run(cli.parse_args().folder)
