"""Search for a pair of short integer rows by looking at the carries of their
signed diagonal sums. The search does not take divisors or prime labels.
"""
from itertools import product
from math import isqrt
from functools import lru_cache


def shift(a):
    return (-a[-1],)+a[:-1]


def columns(a):
    for _ in a:
        yield a
        a=shift(a)


def contract(a,b):
    out=[0]*len(a)
    for c,col in zip(b,columns(a)):
        for j,u in enumerate(col):out[j]+=c*u
    return tuple(out)


def local(x,a,b,h):
    """Certificate checker. Independent of the search and of any factor."""
    if x<2 or x%2 or not (len(a)==len(b)==len(h)>=2):return False
    if not all(type(v) is int for line in (a,b,h) for v in line):return False
    if not 0<max(map(abs,a))<=isqrt(x) or not 0<max(map(abs,b))<=x//2:return False
    return contract(a,b)==tuple(x*v-w for v,w in zip(h,shift(h)))


def canonical(a):
    # Lexicographically greatest rotation, allowing the global sign.
    return all(a>=z and a>=tuple(-t for t in z) for z in columns(a))


@lru_cache(None)
def patterns(d,bound):
    # Simultaneous rotation of both input rows is not required.
    if bound<1:return ()
    return tuple((a,)+tail for a in range(1,bound+1)
                 for tail in product(range(-a,a+1),repeat=d-1)
                 if canonical((a,)+tail))


def undo(a):
    """Find V,L with a*V=(L,0,...,0) by successively erasing odd positions."""
    if len(a)==1:
        if a[0]==0:raise ArithmeticError('singular')
        return ((1 if a[0]>0 else -1),),abs(a[0])
    flip=tuple(-v if j%2 else v for j,v in enumerate(a))
    z=contract(a,flip)
    if any(z[1::2]):raise ArithmeticError('odd positions remained')
    v,L=undo(z[::2])
    return contract(flip,tuple(w for t in v for w in (t,0))),L


def shadow(x,d,prune=True):
    """Return a first local certificate or None after exhausting the boxes."""
    if type(x) is not int or x<2 or x%2 or d<2 or d&(d-1):raise ValueError('even x, power-of-two dimension')
    if (2*isqrt(x)+1)**d>200000:raise ValueError('reference search for small cases')
    stats=dict(rows=0,pairs=0,skipped=0,decoded=0,inside=0)
    for a in patterns(d,isqrt(x)):
        stats['rows']+=1
        v,L=undo(a)
        if L==1:continue
        radius=(sum(map(abs,a))-1)//2
        if radius==0:continue
        # h_j and h_(j+d/2) share the same unknown row rotated by a quarter turn.
        diag=sum(max(abs(t),abs(u)) for t,u in zip(a[:d//2],a[d//2:]))
        if (2*radius+1)**d>7000000:raise ValueError('reference carry box too large')
        for h in patterns(d,radius):
            stats['pairs']+=1
            if prune and any(abs(t)+abs(u)>=diag for t,u in zip(h[:d//2],h[d//2:])):
                stats['skipped']+=1
                continue
            stats['decoded']+=1
            z=contract(v,h)
            if any(2*abs(t)>=L for t in z):continue
            stats['inside']+=1
            nums=tuple(x*t-u for t,u in zip(z,shift(z)))
            if any(t%L for t in nums):continue
            b=tuple(t//L for t in nums)
            if not local(x,a,b,h):raise ArithmeticError('invalid reconstructed table')
            return (a,b,h),stats
    return None,stats


def phases(v,L):
    """Start at zero. Add rotations of v modulo L until all are included."""
    zero=(0,)*len(v)
    known={zero}
    for step in columns(v):
        step=tuple(s%L for s in step)
        if step in known:continue
        # Translate the entire old set until this direction returns to it.
        # Keep the old set frozen while deciding where the return occurs.
        old=known
        known=old.copy()
        w=step
        while w not in old:
            for y in old:
                known.add(tuple((b+c)%L for b,c in zip(w,y)))
            w=tuple((b+c)%L for b,c in zip(w,step))
    return known


def visible(a):
    """All centered carry sources for one row, taking one per signed rotation."""
    v,L=undo(a)
    if L==1:return
    for y in sorted(phases(v,L)):
        if not y[0] or 2*y[0]>=L or any(2*z==L for z in y):continue
        z=tuple(t if 2*t<L else t-L for t in y)
        if z[0]!=max(map(abs,z)) or not canonical(z):continue
        yield z,L


def direct(x,d,bound=None):
    """Generate possible centers without scanning a box of carry words."""
    if type(x) is not int or x<2 or x%2 or d<2 or d&(d-1):raise ValueError('even x, power-of-two dimension')
    minimal=isqrt(x-1)
    if bound is None:bound=minimal
    if not minimal<=bound<=isqrt(x):raise ValueError('insufficient or excessive row bound')
    if (2*bound+1)**d>200000:raise ValueError('reference search for small cases')
    stats=dict(rows=0,centers=0)
    for a in patterns(d,bound):
        stats['rows']+=1
        for z,L in visible(a):
            stats['centers']+=1
            nums=tuple(x*r-s for r,s in zip(z,shift(z)))
            if any(t%L for t in nums):continue
            b=tuple(t//L for t in nums)
            h=tuple(t//L for t in contract(a,z))
            if not local(x,a,b,h):raise ArithmeticError('bad phase')
            return (a,b,h),stats
    return None,stats
