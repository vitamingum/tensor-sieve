"""Isolated PRPLL transform trials at one fixed exponent. No assignments or uploads."""
import argparse
import hashlib
import os
from pathlib import Path
import re
from statistics import median
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
PRPLL = ROOT / 'build/gpuowl/build-metal/prpll'
P = 150_000_001
STEPS = 2_000
# Low 64 bits from the initial hybrid and integer runs, after exactly STEPS.
EXPECTED = 'ab2b98556e771a7e'
CHECK_SHA256 = 'e8fc90afae04d69d511ecca524a88437977a2813126c6dfee4e0dd9c16b1aec0'
CONFIGS = {
    'default': (),
    'integer': ('-fft', '1:512:8:512:202'),
    'hybrid': ('-fft', '4:512:6:512:202'),
    'fp31': ('-fft', '50:512:16:512:202'),
    'inplace': ('-fft', '1:512:8:512:202', '-use', 'INPLACE=1'),
    'tiled': ('-fft', '1:512:8:512:202', '-use', 'INPLACE=2'),
    'integer101': ('-fft', '1:512:8:512:101'),
    'hybrid101': ('-fft', '4:512:6:512:101'),
    'fp61': ('-fft', '2:512:9:512:202'),
    'weights': ('-fft', '1:512:8:512:202', '-use', 'NTT_WEIGHT_TABLE=1'),
}


def read_timing(log):
    if re.search(r'\bEE\b|\bwarning\b|\berrors?\b|\bfailed\b', log, re.I):
        raise ValueError("PRPLL reported a problem")
    rows = re.findall(rf'\b{P}\s+OK\s+{STEPS}\s+([0-9a-f]{{16}})\s+([0-9.]+) ETA', log)
    if len(rows) != 1 or rows[0][0] != EXPECTED:
        raise ValueError("Missing or inconsistent checked PRP residue")
    return float(rows[0][1])


def check_payload(folder):
    """Check the PRPLL v13 Gerbicz product as well as the printed res64."""
    path = Path(folder) / str(P) / f'{P}-{STEPS:09d}.prp'
    header, payload = path.read_bytes().split(b'\n', 1)
    prefix = f'OWL PRP 13 N=1*2^{P}-1 k={STEPS} block=1000 res64={EXPECTED} err=0 '
    if not header.startswith(prefix.encode()) or len(payload) != 4 + 4*((P+31)//32):
        raise ValueError('Unexpected PRPLL checkpoint format')
    # 4-byte CRC followed by little-endian words. The two blocks begin
    # at squarings 0 and 1000. Use an independently verified divisor of M(P).
    q = 18_900_000_127
    projection = int.from_bytes(payload[4:], 'little') % q
    digest = hashlib.sha256(payload).hexdigest()
    if projection != pow(3, 1 + 2**1000, q) or digest != CHECK_SHA256:
        raise ValueError('Gerbicz product differs from the reference')
    return projection, digest


def run(name, output, binary):
    clt = Path('/Library/Developer/CommandLineTools')
    env = os.environ.copy()
    if (clt / 'usr/bin/clang').exists():
        env['DEVELOPER_DIR'] = str(clt)
    args = [str(binary), '-prp', str(P), '-iters', str(STEPS), '-proof', '0', *CONFIGS[name]]
    # An empty cwd ensures even a repeat starts at step zero. Discard only our
    # own temporary benchmark checkpoint, retaining the log outside the cwd.
    with tempfile.TemporaryDirectory(dir=output.parent) as scratch:
        result = subprocess.run(args, cwd=scratch, env=env, text=True, timeout=120,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        output.write_text(result.stdout)
        result.check_returncode()
        us = read_timing(result.stdout)
        projection, digest = check_payload(scratch)
        output.with_suffix('.check').write_text(f'projection={projection} sha256={digest}\n')
    print(f'{name:12} {us:8.1f} us/step    {P*us/86_400e6:5.2f} projected days', flush=True)
    return us


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, default=PRPLL, help='same pinned PRPLL build for another device')
    parser.add_argument('configs', nargs='+', choices=CONFIGS)
    parser.add_argument('--repeat', type=int, default=1, choices=range(1, 6))
    parser.add_argument('--output', type=Path, required=True, help='new directory for raw logs')
    args = parser.parse_args()
    if len(set(args.configs)) != len(args.configs):
        parser.error('Use --repeat for repeated configurations')
    args.output.mkdir(parents=True, exist_ok=False)
    times = {name: [] for name in args.configs}
    for i in range(args.repeat):
        # Reverse order on alternate passes to reduce order effects.
        for name in args.configs[::(-1)**i]:
            times[name].append(run(name, args.output / f'{i+1}-{name}.log', args.binary.resolve()))
    for name, samples in times.items():
        print(f'{name:12} median {median(samples):.1f} us/step')


if __name__ == '__main__':
    main()
