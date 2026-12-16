"""End-to-end CPU benchmark of the first 128 Lucas steps. No precomputed field."""
import csv
from hashlib import sha256
from pathlib import Path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory
from time import perf_counter_ns as now

from weight_fields import field, make, verify_rows, ROOT

RUN=ROOT/'build'/'weight_run'
SEARCH=ROOT/'build'/'weight_search'
N,L=136279843,23


def cold():
    start=now()
    rows=check_output([SEARCH,'--parallel',str(N),str(L)],text=True)
    after_search=now()
    entry,=csv.DictReader(rows.splitlines())
    n,l,p=(int(entry[k]) for k in ('n','logd','p'))
    if (n,l)!=(N,L):
        raise ValueError('wrong field request')
    certs={}
    row=field(n,l,p,make(p,certs))
    verify_rows(certs,[row])
    with TemporaryDirectory(dir=RUN.parent) as temp:
        target=Path(temp)/'field.csv'
        with target.open('w',newline='') as stream:
            w=csv.writer(stream)
            w.writerow(['n','logd','p','root','twist','bound'])
            w.writerow(row)
        ready=now()
        result=check_output([RUN,target,'--exact128'])
    return result,(p,after_search-start,ready-after_search,now()-start)


def control():
    start=now()
    result=check_output([RUN,'--gmp128'])
    return result,now()-start


def main():
    out=csv.writer(sys.stdout)
    out.writerow(['rep','first','n','steps','p','search_ns','cert_file_ns','hybrid_ns','gmp_ns',
                  'bytes','low64','sha256_gmp_raw','status'])
    for i in range(3):
        if i%2:
            ref,t=control()
            actual,timing=cold()
        else:
            actual,timing=cold()
            ref,t=control()
        if actual!=ref or len(ref)<=4 or int.from_bytes(ref[:4],'big')!=len(ref)-4:
            raise ArithmeticError('wrong output')
        out.writerow([i,'gmp' if i%2 else 'hybrid',N,128,*timing,t,len(ref),
                      int.from_bytes(ref[-8:],'big'),sha256(ref).hexdigest(),'match'])
        sys.stdout.flush()


if __name__=='__main__':
    main()
