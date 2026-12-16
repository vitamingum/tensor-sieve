"""Verify field evidence before timing fused blocks, and check the complete output."""
import csv
from hashlib import sha256
from statistics import median
import subprocess
import sys
import time

from weight_fields import ROOT,OUT,build,verify


def read(name):
    with (OUT/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def signature(n):
    if n==343:
        x=345946302
        for _ in range(128):
            x=(x*x-2)%((9<<343)-1)
        z=x.to_bytes((x.bit_length()+7)//8,'big')
        return sha256(len(z).to_bytes(4,'big')+z).hexdigest()
    if n!=136279843:
        raise ValueError(n)
    signatures={r['sha256_gmp_raw'] for r in read('weight_cold') if r['status']=='match'}
    value,=signatures
    return value


def deep(large):
    prefix='deep' if large else 'deep_small'
    started=time.perf_counter_ns()
    fields=build(prefix)
    cert=time.perf_counter_ns()-started
    n=fields[0][0]
    if len(fields)!=(1024 if large else 1200) or len(set(row[2] for row in fields))!=len(fields):
        raise ValueError('incomplete or repeated field')
    verify()
    print('certified',len(fields),'fields in',cert/1e9,'s',flush=True)
    target=signature(n)
    name=OUT/(prefix+'_trials.csv')
    with name.open('w',newline='') as stream:
        w=csv.writer(stream)
        w.writerow('n logd depth fields crt_bits prep_ns work_ns pack_ns merge_ns finish_ns elapsed_ns ordinary_ns low64 status sha256_gmp_raw certify_file_ns process_ns'.split())
        depths=[2,4,7,10] if large else list(range(1,11))
        for depth in depths:
            begin=time.perf_counter_ns()
            proc=subprocess.run([ROOT/'build'/'deep_fusion',OUT/(prefix+'_fields.csv'),OUT/'weight_fields.csv',
                                 str(depth)],capture_output=True)
            elapsed=time.perf_counter_ns()-begin
            message=proc.stderr.decode()
            if proc.returncode:
                raise ArithmeticError(message)
            line,=[x for x in message.splitlines() if x.startswith('RESULT,')]
            digest=sha256(proc.stdout).hexdigest()
            if digest!=target:
                raise ArithmeticError('full output digest mismatch')
            print(line,digest,flush=True)
            w.writerow([*line.split(',')[1:],digest,cert,elapsed])
            stream.flush()


def pairs():
    rows=build('weight_pair')
    if len(rows)!=24:
        raise ValueError('expect 12 pairs')
    for mode in ('seed','stress','record','dense','full'):
        p=subprocess.run([ROOT/'build'/'fusion',OUT/'weight_pair_fields.csv',mode],capture_output=True)
        if p.returncode:
            raise ArithmeticError(p.stderr)
        if mode=='seed' and sha256(p.stdout).hexdigest()!=signature(rows[0][0]):
            raise ArithmeticError('wrong 128-step result')
        (OUT/('pair_'+mode+'.csv')).write_bytes(p.stderr if mode=='seed' else p.stdout)
        print('checked',mode,flush=True)


def energy():
    verify()
    proc=subprocess.run([ROOT/'build'/'fusion_energy',OUT/'weight_fields.csv'],capture_output=True,check=True)
    if sha256(proc.stdout).hexdigest()!=signature(136279843):
        raise ArithmeticError('energy replay failed')
    (OUT/'fusion_energy.csv').write_bytes(proc.stderr)


def report():
    from fusion_bounds import input_bound
    rows=read('fusion_energy')
    for j in (2,4,7,10):
        print('minimum for step',128-j,'to 128 in coarse layout',input_bound(int(rows[128-j]['coarse_sum']),2**22,j))
    print('minimum in fine layout for the 55 pairs',
          min(input_bound(int(row['fine_sum']),2**23,2) for row in rows[18:128:2]))
    for prefix in ('weight','weight_pair','deep_small','deep'):
        print(prefix,len(verify(prefix)),'certified fields')
    for name in ('pair_record','pair_seed','pair_dense','pair_full'):
        rows=read(name)
        for n in sorted({int(x['n']) for x in rows}):
            group=[x for x in rows if int(x['n'])==n]
            def ms(k):
                return median(int(x[k+'_ns']) for x in group)/1e6
            print(name,n,'blocks',sum(int(x['fused']) for x in group),'fallback',
                  sum(int(x['fallback']) for x in group),'peak',max(float(x['ratio']) for x in group),
                  'ms', {k:round(ms(k),4) for k in ('guard','lanes','carry','block','base','total','base_total')})
    for x in read('deep_trials'):
        print('depth',x['depth'],'fields',x['fields'],'CRT bits',x['crt_bits'],'seconds',
              int(x['elapsed_ns'])/1e9,int(x['ordinary_ns'])/1e9,
              'cost ratio',round(int(x['elapsed_ns'])/int(x['ordinary_ns']),2))


if __name__=='__main__':
    option=sys.argv[1] if len(sys.argv)>1 else 'report'
    if option=='report':
        report()
    elif option=='pairs':
        pairs()
    elif option=='energy':
        energy()
    elif option in ('deep','small'):
        deep(option=='deep')
    else:
        raise SystemExit('report | pairs | energy | deep | small')
