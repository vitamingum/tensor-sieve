"""Regenerate the scan and independently certify each positive output."""
import argparse
import csv
from hashlib import sha256
from math import gcd
from pathlib import Path
from statistics import median
import subprocess
import zipfile
from paired_generator import Center,sieve_pairs

RESULTS=Path('results')
SIZES={128:5000,256:2000,512:1000,1024:300,2048:200,4096:180}


def cases():
    for h,count in SIZES.items():
        values=sieve_pairs(h,9000000,50000)
        if len(values)<count:raise ArithmeticError('insufficient test cases')
        yield from values[:count]


def projected_real(u,j,h,n):
    """Real part of (u+i)^(j*2^(h-1)) modulo n, by Gaussian arithmetic."""
    a,b=1,0
    for bit in bin(j)[2:]:
        a,b=(a*a-b*b)%n,(2*a*b)%n
        if bit=='1':a,b=(u*a-b)%n,(a+u*b)%n
    for _ in range(h-1):
        a,b=(a*a-b*b)%n,(2*a*b)%n
    return a


def certify(pair,sign,u):
    if sign not in (-1,1):return False
    n=pair.t()+sign
    return gcd(u*u+1,n)==1 and projected_real(u,pair.j,pair.h,n)==0


def second_seed(pair,sign):
    for u in range(2,100):
        if certify(pair,sign,u):return u
    raise ArithmeticError(('failed second path',pair,sign))


def scan():
    stream=''.join(f'{pair.h} {pair.j}\n' for pair in cases())
    result=subprocess.check_output(['build/paired_search','compare'],input=stream,text=True)
    (RESULTS/'paired_scan.csv').write_text(result)


def audit():
    with (RESULTS/'paired_scan.csv').open() as f:rows=list(csv.DictReader(f))
    with (RESULTS/'paired_primes.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['h','j','sign','digits','second_u','prime_decimal'])
        for row,pair in zip(rows,cases(),strict=True):
            if (int(row['h']),int(row['j']))!=(pair.h,pair.j):raise ValueError('input mismatch')
            for bit,sign in [(1,-1),(2,1)]:
                if int(row['mask'])&bit:
                    n=pair.t()+sign
                    u=second_seed(pair,sign)
                    w.writerow([pair.h,pair.j,sign,len(str(n)),u,n])
    with (RESULTS/'paired_summary.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['h','pairs','primes','twins','median_joint_ms','median_split_ms','joint_over_split'])
        for h in SIZES:
            sub=[r for r in rows if int(r['h'])==h]
            primes=sum(int(r['mask']).bit_count() for r in sub)
            twins=sum(r['mask']=='3' for r in sub)
            a,b=[median(int(r[key]) for r in sub)/1e6 for key in ('joint_ns','split_ns')]
            w.writerow([h,len(sub),primes,twins,a,b,a/b])
    with (RESULTS/'paired_fixed.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['k','h','mask','prime_count'])
        for k in range(1,101):
            pair=Center.family(k)
            result=pair.evaluate()
            mask=sum(1 if n<pair.t() else 2 for n in result)
            for n in result:second_seed(pair,n-pair.t())
            w.writerow([k,pair.h,mask,len(result)])


def export():
    folder=Path('build/record_pair')
    folder.mkdir(exist_ok=True)
    for name,extra in [('paired_screen',[]),('paired_record',[str(folder)])]:
        data=subprocess.check_output(['build/'+name,*extra])
        (RESULTS/(name+'.csv')).write_bytes(data)
    package_decimals()


def package_decimals():
    folder=Path('build/record_pair')
    info=next(csv.DictReader((RESULTS/'paired_record.csv').read_text().splitlines()))
    pair=Center.family(int(info['k']))
    with (RESULTS/'paired_screen.csv').open() as f:
        record=next(r for r in csv.DictReader(f) if r['k']==info['k'])
    if record['minus_factor']!='0' or record['plus_factor']!='0':
        raise ValueError('failed the screen')
    if info['h']!=record['h'] or int(info['h'])!=pair.h:raise ValueError('exponent')
    checksums=[]
    for name,sign in [('lower.txt',-1),('upper.txt',1)]:
        data=(folder/name).read_bytes()
        if len(data)!=int(info['decimal_digits_each'])+1 or not data.endswith(b'\n'):
            raise ValueError('length')
        for m in [1000000007,2**61-1]:
            rem=0
            for i in range(0,len(data)-1,2000):
                fragment=data[i:min(i+2000,len(data)-1)]
                rem=(rem*pow(10,len(fragment),m)+int(fragment))%m
            if rem!=(9*pow(2,pair.h,m)+sign)%m:raise ValueError('decimal check')
        checksums.append(sha256(data).hexdigest()+'  '+name)
    (folder/'SHA256SUMS').write_text('\n'.join(checksums)+'\n')
    (folder/'STATUS.txt').write_text(
        'UNCLASSIFIED CANDIDATES. No primality claim.\n'
        f'lower.txt = 9 * 2^{pair.h} - 1\nupper.txt = 9 * 2^{pair.h} + 1\n'
        'Both passed trial factors through 1,000,000,000.\n'
        'Each file contains a single decimal integer and a final LF.\n'
        'The shared initial trace is -8483805110 / 10604499373 modulo their product.\n'
        f"Verified {info['completed_steps']} of {info['check_steps']} trace steps.\n"
        'The checkpoint equals (checkpoint_num + checkpoint_lift * lower * upper) / checkpoint_den.\n'
        'The full trace calculation has not been performed.\n')
    archive='unclassified-pair-22833448.zip'
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=3) as z:
        for name in ['STATUS.txt','SHA256SUMS','lower.txt','upper.txt']:z.write(folder/name,name)
        for name in ['paired_record.csv','paired_screen.csv']:z.write(RESULTS/name,name)
    with zipfile.ZipFile(archive) as z:
        if z.testzip() is not None:raise ValueError('corrupt archive')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=['scan','audit','export','package'])
    args=parser.parse_args()
    RESULTS.mkdir(exist_ok=True)
    if args.action=='scan':scan();audit()
    elif args.action=='audit':audit()
    elif args.action=='package':package_decimals()
    else:export()
