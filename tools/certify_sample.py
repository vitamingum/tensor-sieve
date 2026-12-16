"""Regenerate recursive Lucas primality witnesses. Verification doesn't use GNU factor."""
import csv
from math import prod, gcd
from pathlib import Path
import shutil
import subprocess
import json

DATA = Path(__file__).resolve().parents[1] / 'data'


def generate():
    exe = shutil.which('gfactor') or shutil.which('factor')
    with (DATA/'primenet_148m.csv').open() as f:
        pairs = [(int(row['p']), int(row['q'])) for row in csv.DictReader(f)]
    # Remove the known prime exponent before asking GNU factor about q-1.
    base = {q: p for p, q in pairs}
    raw = subprocess.run([exe], input=''.join(f'{q+1}\n' for q in base),
                         text=True, capture_output=True, check=True)
    plus = {q: [int(z) for z in line.split(':')[1].split()]
            for q,line in zip(base,raw.stdout.splitlines(),strict=True)}
    if any(prod(f) != q+1 for q,f in plus.items()):
        raise ValueError('Invalid factorization')
    (DATA/'primenet_plus.json').write_text(json.dumps(plus,separators=(',',':'))+'\n')
    pending = set(base) | {r for fs in plus.values() for r in fs if r>=10000}
    certs = {}
    while pending:
        keys = sorted(pending)
        inputs = [(q-1)//base.get(q, 1) for q in keys]
        result = subprocess.run([exe], input=''.join(f'{n}\n' for n in inputs),
                                text=True, capture_output=True, check=True)
        for q, line in zip(keys, result.stdout.splitlines(), strict=True):
            factors = [int(a) for a in line.split(':')[1].split()]
            if q in base:
                factors.append(base[q])
            if prod(factors) != q-1:
                raise ValueError(q)
            witness = next(a for a in range(2, 1000) if pow(a, q-1, q) == 1
                           and all(gcd(pow(a,(q-1)//r,q)-1,q)==1 for r in set(factors)))
            certs[q] = [witness, sorted(factors)]
            pending.update(r for r in factors if r>=10_000 and r not in certs)
        pending.difference_update(certs)
    print(len(certs), 'certificates')
    (DATA/'primenet_certificates.json').write_text('{\n' + ',\n'.join(
        f'  "{n}": '+json.dumps(v, separators=(',',':')) for n,v in sorted(certs.items()))+'\n}\n')


if __name__ == "__main__":
    generate()
