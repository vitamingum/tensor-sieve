"""Research prototype. A fast check is probabilistic, not a primality theorem.

Use verify_raw for fresh private randomness on a fixed checkpoint array.
The compact form additionally models SHAKE256 as a random oracle.
An ordinary deterministic test is included for independent confirmation.
"""
import ctypes as ct
from dataclasses import dataclass
from functools import lru_cache
from hashlib import shake_256
from math import gcd
from pathlib import Path
from secrets import randbits
from struct import pack


@lru_cache(maxsize=1)
def accelerator():
    lib=ct.CDLL(str(Path(__file__).resolve().parent/'build/order_kernel.so'))
    f=lib.order_op
    f.argtypes=[ct.c_uint,ct.c_ulong,ct.c_uint,ct.c_char_p,ct.c_void_p,
                ct.c_char_p,ct.c_uint,ct.c_uint]
    f.restype=ct.c_int
    f.ll=lib.order_ll
    f.ll.argtypes=[ct.c_uint]
    f.ll.restype=ct.c_int
    return f


class Group:
    """k=0 uses norm one in (Z/N)[sqrt(3)]. k>0 uses the Proth unit group."""
    def __init__(self,n,k=0,native=False):
        if type(n)!=int or type(k)!=int or not 7<=n<=200000 or not 0<=k<1<<min(63,n):
            raise ValueError('outside local test range')
        if (k and (n%2 or k%6!=1)) or (not k and n%2==0):
            raise ValueError('wrong family')
        self.n,self.k=n,k
        self.N=(k<<n)+1 if k else (1<<n)-1
        self.base=(pow(3,k,self.N),) if k else (2,1)
        self.minus=(self.N-1,) if k else (self.N-1,0)
        self.one=(1,) if k else (1,0)
        self.width=(self.N.bit_length()+7)//8
        self.size=self.width*len(self.base)
        self.native=accelerator() if native else None

    def member(self,x):
        if type(x)!=tuple or len(x)!=len(self.base) or not all(
              type(v)==int and 0<=v<self.N for v in x):
            return False
        if self.k:
            return gcd(x[0],self.N)==1
        return (x[0]**2-3*x[1]**2)%self.N==1

    def encode(self,x):
        return b''.join(z.to_bytes(self.width,'little') for z in x)

    def decode(self,b):
        if len(b)!=self.size:
            raise ValueError('wrong width')
        return tuple(int.from_bytes(b[i:i+self.width],'little') for i in range(0,len(b),self.width))

    def _op(self,x,steps,e=None,y=()):
        exp=b'' if e is None else e.to_bytes(max(1,(e.bit_length()+7)//8),'little')
        out=ct.create_string_buffer(self.size)
        if self.native(self.n,self.k,self.width,self.encode(x+y),out,exp,len(exp),steps):
            raise ValueError('invalid kernel input')
        return self.decode(out.raw)

    def mul(self,x,y):
        if self.k:
            return (x[0]*y[0]%self.N,)
        a,b=x
        u,v=y
        return ((a*u+3*b*v)%self.N,(a*v+b*u)%self.N)

    def squares(self,x,steps):
        if not 0<=steps<=self.n:
            raise ValueError('step count')
        if self.native:
            return self._op(x,steps)
        if self.k:
            return (pow(x[0],1<<steps,self.N),)
        for _ in range(steps):
            x=self.mul(x,x)
        return x

    def combine(self,x,c,y):
        """x^c y. All native inputs have already passed a membership check."""
        if self.native:
            return self._op(x,0,c,y)
        if self.k:
            return (pow(x[0],c,self.N)*y[0]%self.N,)
        while c:
            if c&1:
                y=self.mul(x,y)
            c>>=1
            if c:
                x=self.mul(x,x)
        return y

    def direct(self):
        if self.k:
            return self.squares(self.base,self.n-1)==self.minus
        # Independent scalar LL, including for a native pair test.
        if self.native:
            result=self.native.ll(self.n)
            if result<0:
                raise ArithmeticError('invalid LL input')
            return bool(result)
        a=4
        for _ in range(self.n-2):
            y=a*a
            a=(y&self.N)+(y>>self.n)-2
            if a<0:
                a+=self.N
            elif a>=self.N:
                a-=self.N
        return a==0


@dataclass(frozen=True)
class Plan:
    rounds: int
    bits: int=144

    def prefix(self,n):
        if type(self.rounds)!=int or type(self.bits)!=int or not (
             1<=self.rounds<=16 and 128<=self.bits<=256 and self.bits%8==0):
            raise ValueError('unsupported verification plan')
        t=n-1-self.guard
        if t<1<<self.rounds:
            raise ValueError('too small for the verification plan')
        return t

    @property
    def guard(self):
        return self.rounds*self.bits


def indices(start,t,r):
    """Preorder of midpoint locations. Odd lengths first advance the left endpoint."""
    if r:
        h=t//2
        left=start+(t&1)
        mid=left+h
        yield mid
        yield from indices(left,h,r-1)
        yield from indices(mid,h,r-1)


def checkpoints(g,plan):
    """Ordinary full chain with cached intermediates. Reject non-primes."""
    t=plan.prefix(g.n)
    places=list(indices(0,t,plan.rounds))
    x=g.base
    saved={}
    pos=0
    for j in sorted(places)+[t]:
        x=g.squares(x,j-pos)
        saved[j]=x
        pos=j
    if g.squares(x,plan.guard)!=g.minus:
        raise ValueError('ordinary order test failed')
    return (x,)+tuple(saved[j] for j in places)


def contract(g,tree,c):
    """Multiplicative contraction of the two remaining subtrees with (c,1)."""
    split=(len(tree)+1)//2
    return tuple(g.combine(a,c,b) for a,b in zip(tree[1:split],tree[split:]))


def domain(g,plan,y):
    return b'order-experiment-v1\0'+pack('>IQHH',g.n,g.k,plan.rounds,plan.bits)+g.encode(y)


def challenge(prefix,g,plan,i,mu):
    """Bind all earlier challenges and group elements before asking for the next."""
    prefix+=bytes([i])+g.encode(mu)
    b=shake_256(prefix).digest(plan.bits//8)
    return prefix+b,int.from_bytes(b,'big')


def compact(g,plan,raw):
    """Convert an honest checkpoint tree to R+1 group elements."""
    plan.prefix(g.n)
    if len(raw)!=(1<<plan.rounds) or not all(map(g.member,raw)):
        raise ValueError('invalid tree')
    y,tree=raw[0],raw[1:]
    prefix=domain(g,plan,y)
    out=[y]
    for i in range(plan.rounds):
        mu=tree[0]
        out.append(mu)
        prefix,c=challenge(prefix,g,plan,i,mu)
        tree=contract(g,tree,c)
    return tuple(out)


def _verify(g,plan,proof,raw):
    t=plan.prefix(g.n)
    if type(proof)!=tuple or len(proof)!=(1<<plan.rounds if raw else 1+plan.rounds):
        return False
    if not all(map(g.member,proof)):
        return False
    x,y=g.base,proof[0]
    if g.squares(y,plan.guard)!=g.minus:
        return False
    tree=proof[1:]
    prefix=domain(g,plan,y)
    for i in range(plan.rounds):
        if t&1:
            x=g.squares(x,1)
        mu=tree[0] if raw else proof[i+1]
        if raw:
            c=randbits(plan.bits)
            tree=contract(g,tree,c)
        else:
            prefix,c=challenge(prefix,g,plan,i,mu)
        x=g.combine(x,c,mu)
        y=g.combine(mu,c,y)
        t//=2
    return g.squares(x,t)==y


def verify_raw(g,plan,proof):
    """For a fixed composite and fixed tree, false acceptance <= R*2^-bits."""
    return _verify(g,plan,proof,True)


def verify_compact(g,plan,proof):
    """Research-only Fiat-Shamir transcript. See ORDER.md for the model."""
    return _verify(g,plan,proof,False)


def payload(g,proof):
    return b''.join(map(g.encode,proof))


def parse_compact(g,plan,data):
    plan.prefix(g.n)
    if len(data)!=(1+plan.rounds)*g.size:
        raise ValueError('invalid proof length')
    return tuple(g.decode(data[j:j+g.size]) for j in range(0,len(data),g.size))
