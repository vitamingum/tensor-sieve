"""Audit saved second-round results. Replays use only Python's standard library."""
from collections import Counter
from hashlib import sha256
from statistics import median

from double import counts
from replay import DATA, replay, summary
from score import prime, lucas_lehmer
from verify import rows, check


def audit_replay():
    check(sha256((DATA/'primenet_148m.csv').read_bytes()).hexdigest() ==
          '06aa6be33b7850e4da06e7ca995ec3ab65ad3df3b8139921f918b8c40ef6f758',
          'Sample changed')
    saved = rows('replay.csv')
    # Re-proves each prime q and regenerates all simulated outcomes.
    for actual, expected in zip(replay(),saved,strict=True):
        check({k:str(v) for k,v in actual.items()}==expected, 'Replay disagreement')
    check(len(saved)==1000 and len({z['p'] for z in saved})==986,'Sample size')
    summary(saved)


def paired(name, factors):
    first, second = (rows(name+i+'.csv') for i in ('','2'))
    for a,b in zip(first,second,strict=True):
        p = int(a['p'])
        check(prime(p) and all(a[k]==b[k] for k in a if not k.endswith('_ns')),
              f'Inconsistent repeat at {p}')
        for r in a,b:
            for key in factors:
                g = int(r[key] or 0)
                if g:
                    check(1<g<(1<<p)-1 and pow(2,p,g)==1 and r.get('prp_pass')!='1',
                          f'Bad divisor at {p}')
            check(all(int(r[k])>0 for k in r if k.endswith('_ns') and r[k]),
                  'Invalid timing')
    return first,second


def screen_stats():
    blind = paired('blind',('factor','trace4','wide'))
    powers = paired('powers',('base','power','grid','long'))
    holdout = paired('holdout',('trace','wide','x30','x900'))
    check([int(r['p']) for r in blind[0]]==[p for p in range(4097,16385) if prime(p)],
          'Blind coverage')
    print('Filters', Counter(r['baseline'] for r in blind[0]))
    survivors = {r['p']:r for r in blind[0] if r['baseline']=='survived'}
    check({r['p'] for r in survivors.values() if int(r['prp_pass'])}==
          {'4253','4423','9689','9941','11213'}, 'Passes')
    check({r['p']:r['factor'] for r in blind[0] if r['baseline'] in ('p2','survived')}
          =={r['p']:r['base'] for r in powers[0]},'Grid mismatch')
    check(all(r['prp_pass']==survivors.get(r['p'],{'prp_pass':'0'})['prp_pass']
              for r in powers[0]),'PRP disagreement')
    h = [int(r['p']) for r in holdout[0]]
    check(len(h)==885 and h==sorted(set(h)) and 16384<min(h)<max(h)<=32768,'Fresh sample')
    for attempt in blind:
        group = [r for r in attempt if r['baseline']=='survived']
        t = sum(int(r['prp_ns']) for r in group)
        for key,time in [('trace4','trace_ns'), ('wide','wide_ns')]:
            hits=[r for r in group if int(r[key])]
            cost=sum(int(r[time]) for r in group)
            saved=sum(int(r['prp_ns']) for r in hits)
            print(f'{key} hits {len(hits)}, baseline {t/1e9:.5f}s, cost {cost/1e9:.5f}s, '
                  f'avoided {saved/1e9:.5f}s, net {(saved-cost)/t:.3%}, '
                  f'10x requires {0.9+cost/t:.2%}')
    for group in powers:
        for key in ('base','power','grid','long'):
            hits=[r for r in group if int(r[key])]
            cost=sum(int(r[key+'_ns']) for r in group)
            final=cost+sum(int(r['prp_ns']) for r in group if not int(r[key]))
            if key=='base':
                ref=final
            print(f'{key} hits {len(hits)}, cost {cost/1e9:.5f}s, '
                  f'total {final/1e9:.5f}s, reduction {1-final/ref:.3%}')
    for group in holdout:
        for k in ('trace','wide','x30','x900'):
            hits=sum(int(r[k])>0 for r in group)
            c=sum(int(r[k+'_ns']) for r in group)/1e9
            print(f'{k} fresh hits {hits}, {c:.5f}s, {1000*c/hits:.2f} ms per hit')


def transforms():
    diagnostic=rows('diagnose.csv')
    check([(int(r['repeat']),int(r['early_minus_exact']),int(r['late_minus_exact']))
           for r in diagnostic]==[(i,1,0) for i in range(4)],'First-step mismatch')
    for file in ('transform','center','large','late'):
        data=rows(file+'.csv')
        small=file in ('transform','center')
        check(len(data)==(96 if small else 8),'Truncated transform data')
        for key in sorted(set((int(r['p']),int(r['words']),int(r['batch'])) for r in data)):
            p,n,k=key
            group=[r for r in data if (int(r['p']),int(r['words']),int(r['batch']))==key]
            check(sorted(int(r['repeat']) for r in group)==list(range(4)),'Repeat count')
            if small:
                expected='guard' if (k==2 and p>=524287) or (k==3 and file=='transform') else 'match'
            else:
                expected='mismatch' if n==2**23 and file=='large' else 'match'
            check(all(r['status']==expected for r in group),'Different transform outcome')
            steps=p-2 if p<20000 else (128 if p<=262147 else (32 if small else 4))
            check(all(int(r['steps'])==steps and int(r['full'])==(p<20000)
                      and int(r['fold_ns'])>0 and int(r['fft_ns'])>0 for r in group),
                  'Inconsistent trial')
            line=f'{file} {p} n={n} k={k} {expected}'
            if expected=='match':
                ref,fft=(median(int(r[k]) for r in group)/steps/1e3 for k in ('fold_ns','fft_ns'))
                line+=f' {fft:.3f} us/step, {ref/fft:.3f}x vs fold'
            print(line)


def witnesses():
    data=rows('witness.csv')
    for n,row in zip((n for n in range(13,128) if prime(n)), data,strict=True):
        check(list(map(str,counts(n)))==list(row.values()),'Witness replay')
        check(lucas_lehmer(n)==bool(int(row['accepted'])), 'Checkpoint inconsistency')
    print('Witness experiments',len(data),'sparse seeds',sum(int(r['sparse_seeds']) for r in data))


if __name__=='__main__':
    audit_replay()
    screen_stats()
    transforms()
    witnesses()
