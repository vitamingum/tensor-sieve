"""Standalone arithmetic checks of every integer in the demonstration window."""
from math import gcd,prod,isqrt
from functools import lru_cache
from pathlib import Path
import subprocess,csv,json,sys
ROOT=Path(__file__).resolve().parent
F=ROOT/'results/reverse_window_61.csv'
G=ROOT/'results/reverse_certificates.json'
H=(1<<61)-1
L=H-99999


def build():
    from weight_fields import make
    binary=ROOT/'build/reverse_window'
    for cut,path in [(64,F),(0,ROOT/'build/reverse_dense.csv')]:
        subprocess.run([binary,path],input=f'{L} {H} {cut}\n',text=True,check=True)
    if F.read_bytes()!=(ROOT/'build/reverse_dense.csv').read_bytes():
        raise AssertionError('rank or divisor mismatch')
    cert={}
    with F.open() as f:
        for row in csv.DictReader(f):
            if not int(row['rank']):make(int(row['N']),cert)
    with (F.parent/'reverse_mersenne.csv').open() as f:
        for row in csv.DictReader(f):
            n=(1<<int(row['p']))-1
            # A complete smaller-divisor list contains all prime factors
            # except possibly the last. Certify them separately.
            for d in map(int,row['lower_divisors'].split()):
                while n%d==0:
                    make(d,cert)
                    n//=d
            if n>1:make(n,cert)
    G.write_text(json.dumps(cert,separators=(',',':'),sort_keys=True)+'\n')


def audit():
    cert=json.loads(G.read_text())
    @lru_cache(None)
    def proof(n):
        if n==2:return True
        if n<3:return False
        a,parts=cert[str(n)]
        return (prod(parts)==n-1 and 1<a<n and pow(a,n-1,n)==1 and
                all(1<q<n and proof(q) and gcd(n,pow(a,(n-1)//q,n)-1)==1 for q in set(parts)))
    blank,marked=0,0
    with F.open() as f:
        for n,row in enumerate(csv.DictReader(f),L):
            rank,d=int(row['rank']),int(row['least_factor_or_zero'])
            if n!=int(row['N']):raise ValueError('missing or unordered index')
            if rank==d==0 and proof(n):blank+=1
            elif rank>0 and 1<d<n and n%d==0:marked+=1
            else:raise ValueError(n)
    if blank+marked!=H-L+1:raise ValueError('coverage')
    print(blank,'prime certificates verified;',marked,'proper divisors verified')
    count=0
    with (F.parent/'reverse_mersenne.csv').open() as f:
        for row in csv.DictReader(f):
            n=(1<<int(row['p']))-1
            remaining=n
            small=list(map(int,row['lower_divisors'].split()))
            parts=[]
            for d in small:
                if d<=1 or d>isqrt(n):raise ValueError('bad divisor')
                while remaining%d==0:
                    parts.append(d)
                    remaining//=d
            if remaining>1:parts.append(remaining)
            if prod(parts)!=n or not all(proof(d) for d in parts):raise ValueError('factor proof')
            all_divisors={1}
            for d in parts:
                all_divisors |= {j*d for j in all_divisors}
            if len(all_divisors)-2!=int(row['rank']):raise ValueError('rank')
            if sorted(d for d in all_divisors if 1<d<=isqrt(n))!=small:raise ValueError('lower factors')
            count+=1
    print(count,'Mersenne divisor lists and ranks verified')


if __name__=='__main__':
    if '--build' in sys.argv:build()
    audit()
