"""Extract status and independently check a divisor where given. No user data saved."""
import csv
from html import unescape
from pathlib import Path
import re
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from score import prime

def parse(path):
    text=unescape(re.sub('<[^>]+>',' ',Path(path).read_text().split('<main>')[-1]))
    text=re.sub(r'\s+',' ',text)
    parts=re.split(r'\b(150 0\d\d \d{3})\b', text)[1:]
    rows=[]
    for tag,chunk in zip(parts[::2],parts[1::2],strict=True):
        n=int(tag.replace(' ',''))
        q=bits=b1=b2=''
        if 'Factored Factor' in chunk:
            status='factor'
            q=int(re.search(r'Factored Factor Digits Bits Date (\d+) ',chunk)[1])
            if not 1<q or not q.bit_length()<n or pow(2,n,q)!=1:
                raise ValueError(f'invalid divisor at {n}')
        elif chunk.startswith(' Composite: proven not-prime with PRP'):
            status='PRP'
        elif chunk.startswith(' Composite: proven not-prime with Lucas-'):
            status='LL'
        elif chunk.startswith(' No known factors, not tested for primality'):
            status='untested'
            bits=int(re.search('No factors below 2 (\\d+)',chunk)[1])
            bounds=re.search(r'B1 = ([0-9 ]+)B2 = ([0-9 ]+)',chunk)
            if bounds:
                b1,b2=[int(k.replace(' ','')) for k in bounds.groups()]
        else:
            raise ValueError(f'Unknown status at {n}')
        rows.append((n,status,q,int('Assignments Assigned User' in chunk),bits,b1,b2))
    if [row[0] for row in rows]!=[n for n in range(150000001,150010000,2) if prime(n)]:
        raise ValueError('Incomplete public interval')
    return rows

if __name__=='__main__':
    rows=parse(sys.argv[1])
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow(['n','status','verified_divisor','assignment_table','untested_tf_bits','untested_B1','untested_B2'])
    w.writerows(rows)
