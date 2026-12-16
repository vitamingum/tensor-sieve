"""Verify recorded quarter-length zeroes with a separately compiled GMP kernel."""
import csv
from pathlib import Path
import subprocess

ROOT=Path(__file__).resolve().parents[1]


def verify():
    with (ROOT/'results/projection_gmp.csv').open() as f:
        rows=list(csv.DictReader(f))
    positives=[r for r in rows if r['pass']=='1']
    if len(positives)!=28 or len({r['n'] for r in positives})!=14:
        raise ValueError('Unexpected sample')
    payload=''.join(f"{r['n']} {r['hex_witness']}\n" for r in positives)
    args=[ROOT/'build/projection','--verify']
    # Syntax and negative controls before checking the saved values.
    for wrong in ('11 40\n','127 04\n','31\n',''):
        if subprocess.run(args,input=wrong,text=True,capture_output=True).returncode==0:
            raise ArithmeticError('Bad certificate accepted')
    proc=subprocess.run(args,input=payload,text=True,capture_output=True,check=True)
    if proc.stdout.splitlines()!=['Verified zero at n='+r['n'] for r in positives]:
        raise ArithmeticError('Certificate coverage')
    print('Verified 28 witness residues across 14 exponents with independent division')


if __name__=='__main__':
    verify()
