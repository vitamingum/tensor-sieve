"""Exhaustive two-input check of the exponent-matrix minor bounds.
The proof for arbitrary dimension is in LINKS.md.
"""
import csv
from pathlib import Path
from itertools import combinations,combinations_with_replacement
from math import gcd


def metrics(vectors):
    edges={(u-x,v-y) for (u,v),(x,y) in combinations(vectors,2)}
    largest=max(abs(a) for e in edges for a in e)
    loss=max((abs(a)&-abs(a)).bit_length()-1 for e in edges for a in e)
    for (a,b),(c,d) in combinations(edges,2):
        det=abs(a*d-b*c)
        if det:
            largest=max(largest,det)
            div=det//gcd(a,b,c,d)
            loss=max(loss,(div&-div).bit_length()-1)
    return largest,loss


def sweep(maxsteps=5):
    initial=((0,0,0),(1,0,0),(0,1,0))
    states={initial}
    for work in range(maxsteps+1):
        data={}
        future=set()
        for state in states:
            depth=max(t[2] for t in state)
            vectors=[(x,y) for x,y,_ in state]
            largest,loss=metrics(vectors)
            cap=min(work,2*depth)
            if largest>1<<cap or loss>cap:
                raise ArithmeticError((state,largest,loss))
            row=data.setdefault(depth,[0,0,0])
            row[0]+=1
            row[1]=max(row[1],largest)
            row[2]=max(row[2],loss)
            if work==maxsteps:
                continue
            for (a,b,d),(x,y,h) in combinations_with_replacement(state,2):
                if (a+x,b+y) not in vectors:
                    future.add(tuple(sorted(state+((a+x,b+y,1+max(d,h)),))))
        for depth,(count,largest,loss) in sorted(data.items()):
            yield work,depth,count,largest,loss,min(work,2*depth)
        states=future


if __name__=='__main__':
    rows=list(sweep())
    with (Path(__file__).resolve().parent/'results'/'links_minors.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['work','depth','states','max_minor','max_smith_v2','bound'])
        w.writerows(rows)
    print(sum(row[2] for row in rows),'states')
