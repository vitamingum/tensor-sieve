"""Isolated LL throughput probe on a known composite. No work queue or assignments."""
import csv
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import zlib

ROOT=Path(__file__).resolve().parents[1]
BINARY=ROOT/'build/gpuowl/build-metal/prpll'
N=150_000_001
Q=18_900_000_127
STEPS=1000
CONFIGS={'selected':'4:512:6:512:101','default':'4:1K:6:256:101'}


def reduced():
    x=4
    if pow(2,N,Q)!=1:
        raise ArithmeticError('Not a factor')
    for _ in range(STEPS):
        x=(x*x-2)%Q
    return x


def extract(path):
    header,buf=path.read_bytes().split(b'\n',1)
    if not header.startswith(f'OWL LL 13 N=1*2^{N}-1 k={STEPS} time='.encode()):
        raise ValueError(header)
    body=buf[4:]
    if len(body)!=4*((N+31)//32) or int.from_bytes(buf[:4],'little')!=zlib.crc32(body):
        raise ArithmeticError('Checkpoint failed the CRC check')
    x=int.from_bytes(body,'little')
    if x.bit_length()>N or x%Q!=reduced():
        raise ArithmeticError('Failed modular projection')
    return body


def measure(destination):
    destination.mkdir(parents=True,exist_ok=False)
    env=dict(os.environ,DEVELOPER_DIR='/Library/Developer/CommandLineTools')
    ref=None
    with (destination/'steps.csv').open('w') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['layout','repeat','steps','us_per_step','mod_q','sha256'])
        for rep in range(2):
            for name in list(CONFIGS)[::1 if rep==0 else -1]:
                args=[str(BINARY),'-ll',str(N),'-iters',str(STEPS),'-fft',CONFIGS[name],
                      '-use','LL_JACOBI=0']
                with tempfile.TemporaryDirectory(dir=destination) as folder:
                    proc=subprocess.run(args,cwd=folder,env=env,timeout=50,
                              stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
                    log=proc.stdout
                    (destination/f'{name}-{rep}.log').write_text(log)
                    proc.check_returncode()
                    if re.search(r'\bEE\b|\bwarning\b|\berrors?\b|\bfailed\b',log,re.I):
                        raise ValueError(log)
                    matches=re.findall(rf'\b{N}\s+{STEPS}\s+([0-9a-f]{{16}})\s+([0-9.]+) ETA',log)
                    if len(matches)!=1:
                        raise ValueError(log)
                    low,us=matches[0]
                    files=[p for p in (Path(folder)/f'll-{N}').iterdir() if p.stat().st_size>N//8]
                    if len(files)!=1:
                        raise ValueError(files)
                    body=extract(files[0])
                    if int(low,16)!=int.from_bytes(body[:8],'little'):
                        raise ArithmeticError('Low bits mismatch')
                    if ref is None:
                        ref=body
                        (destination/'residue.bin').write_bytes(body)
                    if body!=ref:
                        raise ArithmeticError('Full residues differ')
                    out.writerow([name,rep,STEPS,us,reduced(),hashlib.sha256(body).hexdigest()])
                    f.flush()
                    print(name,rep,us,flush=True)
    print('All full residues match, with independent projection modulo',Q)


if __name__=='__main__':
    measure(Path(sys.argv[1]).resolve())
