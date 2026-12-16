"""Reproduce and verify the comparisons on the previous paired-generator cohort."""
import csv
from pathlib import Path
from statistics import median
import subprocess
import sys

ROOT=Path('results')
EXE='build/paired_speed'
FIXED=[(10,256),(40,64),(68,32),(188,4),(394,1),(730,1),(1384,1)]
METHODS=['joint','split','llr_proth','mr3','gmp25','joint_fold','split_fold',
         'llr_proth_fold','llr_proth_crt']
FAST=METHODS[5:]


def path(name):
    return ROOT/('paired_speed_'+name+'.csv')


def load(file):
    with file.open(newline='') as stream:
        return list(csv.DictReader(stream))


def save(name,rows):
    with path(name).open('w',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def inputs():
    broad=[(int(r['h']),int(r['j']),int(r['mask']),1,1)
           for r in load(ROOT/'paired_scan.csv')]
    fixed=[(6*k+3,9,-1,7,batch) for k,batch in FIXED]
    return {'broad':broad,'fixed':fixed}


def run():
    subprocess.run(['sh','tools/weights_compile.sh','paired_speed.cpp','paired_speed'],check=True)
    for key,mode in [('width','record'),('rounds','balanced')]:
        data=subprocess.check_output([EXE,mode])
        path(key).write_bytes(data)
    for key,rows in inputs().items():
        source=''.join(' '.join(map(str,r))+'\n' for r in rows)
        data=subprocess.check_output([EXE],input=source.encode())
        path(key).write_bytes(data)


def summarize():
    summaries=[]
    for dataset,spec in inputs().items():
        rows=load(path(dataset))
        idx=0
        for ordinal,(h,j,truth,repeats,batch) in enumerate(spec):
            for r in range(repeats):
                row=rows[idx]
                idx+=1
                if [int(row[k]) for k in ['h','j','round','batch','first']]!=[
                        h,j,r+1,batch,(ordinal+4*r)%len(METHODS)]:
                    raise ValueError('input order')
                if truth<0:truth=int(row['truth'])
                if truth!=int(row['truth']) or truth not in range(4):raise ValueError('wrong mask')
                for k in ['mr3_mask','gmp25_mask']:
                    if (int(row[k])&truth)!=truth:raise ValueError('false negative')
                if any(float(row[m+'_ns'])<=0 for m in METHODS):raise ValueError('timing')
        if idx!=len(rows):raise ValueError('unexpected rows')
        for h in sorted({r[0] for r in spec}):
            sub=[r for r in rows if int(r['h'])==h]
            widths=[((int(r['j'])<<h)+s).bit_length() for r in sub for s in (-1,1)]
            output=dict(dataset=dataset,h=h,bits_min=min(widths),bits_max=max(widths),
                        measurements=len(sub),pairs=len(set(r['j'] for r in sub)))
            for method in METHODS:
                output[method+'_ms']=median(float(r[method+'_ns']) for r in sub)/1e6
            summaries.append(output)
        for k in ['mr3_mask','gmp25_mask']:
            print(dataset,k,'composites passing',sum((int(row[k])^int(row['truth'])).bit_count()
                                                       for row in rows))
        if dataset=='broad':
            print('Corpus seconds', {m:round(sum(float(r[m+'_ns']) for r in rows)/1e9,5)
                                     for m in METHODS})
    return summaries


def widths():
    data=[]
    for experiment,methods,rounds in [('width',['joint_plain','split_plain','llr_proth_plain',
                                               'joint_fold','split_fold','llr_proth_fold'],range(1,5)),
                                      ('rounds',FAST,range(25,41))]:
        rows=load(path(experiment))
        for rnd in rounds:
            subset=[r for r in rows if int(r['round'])==rnd]
            if sorted(r['method'] for r in subset)!=sorted(methods):raise ValueError('incomplete round')
        if len(rows)!=len(rounds)*len(methods):raise ValueError('incorrect count')
        for m in methods:
            sub=[r for r in rows if r['method']==m]
            paired=m.startswith('joint') or m.endswith('_crt')
            if experiment=='rounds':
                if any(r['projected_equal']!='yes' for r in sub):raise ValueError('projection')
                if sorted(int(r['position']) for r in sub)!=sorted(list(range(1,5))*4):
                    raise ValueError('unbalanced order')
            elif any(r['checks']!='equal' for r in sub):raise ValueError('residue disagreement')
            for r in sub:
                a,b=([int(r[x]) for x in ['bits1','bits2']] if experiment=='rounds' else
                     [int(r[x]) for x in ['lower_or_joint_bits','upper_bits']])
                if not (0<=(274001389 if paired else 137000695)-a<=64):
                    raise ValueError('wrong operand size')
                if (b!=0 if paired else not 0<=137000695-b<=64):raise ValueError('wrong second operand size')
            values=[int(r['elapsed_ns'])/1e9 for r in sub]
            data.append(dict(experiment=experiment,method=m,rounds=len(sub),min_s=min(values),
                             median_s=median(values),max_s=max(values)))
    return data


if __name__=='__main__':
    if sys.argv[1:]==['--run']:run()
    elif sys.argv[1:]:raise SystemExit('Usage: python3 paired_speed.py [--run]')
    save('summary',summarize())
    save('width_summary',widths())
