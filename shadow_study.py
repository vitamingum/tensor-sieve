"""Reproduce searches without supplying any factors or primality labels."""
import csv
from pathlib import Path
import sys
from time import perf_counter

import circular_table as cyclic
import shadow_table as signed


def save(name,rows):
    folder=Path("results")
    folder.mkdir(exist_ok=True)
    with (folder/("shadow_"+name+".csv")).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=dict.fromkeys(k for r in rows for k in r))
        w.writeheader()
        w.writerows(rows)


def benchmark():
    rows=[]
    for method in (signed.shadow,signed.direct):
        signed.patterns.cache_clear()
        start=perf_counter()
        cert,stats=method(2,8)
        elapsed=perf_counter()-start
        if cert is not None:raise ArithmeticError("unexpected certificate")
        rows.append(dict(method=method.__name__,x=2,d=8,seconds=elapsed,**stats))
    if rows[0]["inside"]!=rows[1]["centers"]:raise ArithmeticError("center mismatch")
    save("benchmark",rows)
    print(rows,flush=True)


def ordinary():
    rows=[]
    for d,maximum in [(2,30),(4,24),(8,4)]:
        for x in range(2,maximum+1,2):
            signed.patterns.cache_clear()
            start=perf_counter()
            cert,stats=signed.direct(x,d)
            elapsed=perf_counter()-start
            if cert and not signed.local(x,*cert):raise ArithmeticError("bad certificate")
            rows.append(dict(x=x,d=d,n=x**d+1,verdict="composite" if cert else "prime",
                             **stats,seconds=elapsed,certificate=cert))
    save("signed",rows)


def circular():
    rows=[]
    for p in [3,5,7,11,13,17,19,23,29,37]:
        methods=[cyclic.mersenne,cyclic.projected] if p<=13 or p==23 else [cyclic.projected]
        for method in methods:
            start=perf_counter()
            if method==cyclic.mersenne:
                verdict,cert,stats=method(p,limit=200000)
            else:
                verdict,cert,stats=method(p,limit=20000 if p>19 else None,row_limit=5000 if p>19 else None)
            elapsed=perf_counter()-start
            if cert and not cyclic.local(*cert):raise ArithmeticError("bad certificate")
            rows.append(dict(p=p,method=method.__name__,verdict=verdict,**stats,
                             seconds=elapsed,certificate=cert))
            print(p,method.__name__,verdict,stats,elapsed,flush=True)
    save("circular",rows)


if __name__=="__main__":
    if sys.argv[1:]==["benchmark"]:benchmark()
    elif sys.argv[1:]==["circular"]:circular()
    else:ordinary()
