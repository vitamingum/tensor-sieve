"""Certify auxiliary fields by recursive Lucas tests. No primality assumption on 9*2^n-1."""
from functools import lru_cache
from itertools import count
from math import gcd,prod
from pathlib import Path
import csv,json

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'


def screen(n):
    # Only a hint for splitting p-1. Every leaf must pass a separate proof.
    if n<3 or n%2==0:
        return n==2
    d=n-1
    while not d%2:
        d//=2
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if a>=n:
            break
        z=pow(a,d,n)
        t=d
        if z==1:
            continue
        while t<n-1 and z!=n-1:
            z=z*z%n
            t*=2
        if z!=n-1:
            return False
    return True


def factors(n):
    if n==1:
        return []
    if screen(n):
        return [n]
    for p in (2,3,5,7,11,13):
        if n%p==0:
            return [p]+factors(n//p)
    for c in count(1):
        x=y=2
        g=1
        while g==1:
            x=(x*x+c)%n
            y=(y*y+c)%n
            y=(y*y+c)%n
            g=gcd(x-y,n)
        if g<n:
            return factors(g)+factors(n//g)


def make(p,certs):
    key=str(p)
    if key not in certs:
        if p==2:
            return 1
        fs=sorted(factors(p-1))
        for f in set(fs):
            make(f,certs)
        g=next(x for x in range(2,min(10000,p)) if pow(x,p-1,p)==1 and
               all(gcd(pow(x,(p-1)//f,p)-1,p)==1 for f in set(fs)))
        certs[key]=[g,fs]
    return certs[key][0]


def field(n,l,p,g):
    D=1<<l
    a=(p-1)//D
    M=9*pow(2,n,p)%p
    if not 0<n or a*D+1!=p or not a%2 or pow(M,a,p)!=1:
        raise ValueError('incompatible field')
    root=pow(g,a,p)
    twist=pow(M,pow(D,-1,a),p)
    if pow(root,D//2,p)!=p-1 or pow(twist,D,p)!=M:
        raise ValueError('bad root')
    width=(n+D-1)//D
    if 25*D<=n<=46*D and 1<<59<p<1<<60:
        # Zero denotes a field for the wide CRT kernel only. No individual signed lift.
        return n,l,p,root,twist,0
    limit=6*(D+16)*(1<<(2*width-2))
    if 2*limit>=p:
        limit=6*(D+3*(n%D)+64)*(1<<(2*(n//D)-2))
    if not (2*limit<p<1<<60 and 2<=width<=24 and n>=2*D):
        raise ValueError('outside exact bounds')
    return n,l,p,root,twist,limit


def verify_rows(certs,rows):
    @lru_cache(None)
    def prime(p):
        if p==2:
            return True
        g,fs=certs[str(p)]
        return (prod(fs)==p-1 and pow(g,p-1,p)==1 and
                all(1<q<p and prime(q) and gcd(pow(g,(p-1)//q,p)-1,p)==1 for q in set(fs)))
    for row in rows:
        n,l,p,*_=row
        if not prime(p) or row!=field(n,l,p,certs[str(p)][0]):
            raise ValueError('invalid certificate')
    return rows


def verify(prefix='weight'):
    certs=json.loads((OUT/(prefix+'_lucas.json')).read_text())
    with (OUT/(prefix+'_fields.csv')).open() as f:
        rows=[tuple(map(int,row)) for row in list(csv.reader(f))[1:]]
    return verify_rows(certs,rows)


def build(prefix='weight'):
    certs={}
    rows=[]
    with (OUT/(prefix+'_search.csv')).open() as f:
        for r in csv.DictReader(f):
            n,l,p=(int(r[x]) for x in ('n','logd','p'))
            rows.append(field(n,l,p,make(p,certs)))
    (OUT/(prefix+'_lucas.json')).write_text(json.dumps(certs,sort_keys=True,indent=1)+'\n')
    with (OUT/(prefix+'_fields.csv')).open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['n','logd','p','root','twist','bound'])
        w.writerows(rows)
    return verify(prefix)


if __name__=='__main__':
    import sys
    rows=build('weight_compact' if sys.argv[1:]==['--compact'] else 'weight')
    print('certified',len(rows),'fields. Record parameters',rows[0])
