"""Deterministic projection checks and a separate one-shot random group check.

The public verifier derives every segment length from n, the family, mode and
number of segments. The start can be untrusted. A rejected certificate alone
is never a compositeness result.
"""
import ctypes as ct
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from math import gcd
from pathlib import Path
from secrets import randbits

from guarded_order import Group
from quarter_proth import bound,cube_case
from study_twin import jacobi
from twin_tensor import iterate,trace

BITS=128
ROOT=Path(__file__).resolve().parent


@lru_cache(maxsize=1)
def backend():
    lib=ct.CDLL(str(ROOT/'build'/'link_kernel.so'))
    lib.trace9.argtypes=[ct.c_uint,ct.c_uint,ct.c_uint,ct.c_char_p,ct.c_void_p]
    lib.trace9.restype=ct.c_int
    lib.combine_proth.argtypes=[ct.c_uint,ct.c_ulong,ct.c_uint,ct.c_uint,ct.c_uint,
                                ct.c_char_p,ct.c_char_p,ct.c_void_p]
    lib.combine_proth.restype=ct.c_int
    return lib


class Projection:
    """Signed k. Supports Proth k=1 mod 6 with even n, and 9*2^n-1 with odd n."""
    def __init__(self,n,k,native=False):
        if type(n)!=int or type(k)!=int or not 128<=n<=200000 or not (k==-9 or 0<k<1<<63):
            raise ValueError('local experiment parameters only')
        if (k>0 and (n%2 or k%6!=1 or cube_case(n,k))) or (k==-9 and not n%2):
            raise ValueError('wrong class or cube exception')
        self.n,self.k,self.native=n,k,native
        self.N=(abs(k)<<n)+(1 if k>0 else -1)
        self.width=(self.N.bit_length()+7)//8
        # Odd n excludes the square case for 9. The cube exception was removed.
        self.r=bound(n,abs(k).bit_length()).r
        if k>0:
            self.g=Group(n,k,native)
            self.base=self.g.base[0]
            self.end=self.N-1
        else:
            self.base=None
            self.end=0
        self.total=n-(1 if k>0 else 2)
        self.depth=self.total-(n-self.r)

    def seed(self):
        if self.k>0:
            return self.base
        if self.n%30==13:
            return 345946302
        a=next((a for a in range(3,10000) if jacobi(a+2,self.N)==-1 and jacobi(a-2,self.N)==1),None)
        if a is None:
            raise ValueError('no generator parameter found')
        return trace(9,a,self.N)

    def encode(self,x):
        return x.to_bytes(self.width,'little')

    def values(self,data,count):
        if type(data)!=bytes or len(data)!=self.width*count:
            return ()
        xs=tuple(int.from_bytes(data[i:i+self.width],'little')
                 for i in range(0,len(data),self.width))
        return xs if all(x<self.N for x in xs) else ()

    def walk(self,x,h):
        if not 0<=h<=self.total or not 0<=x<self.N:
            raise ValueError('bad step input')
        if self.k>0:
            return self.g.squares((x,),h)[0]
        if not self.native:
            return iterate(x,h,self.N)
        out=ct.create_string_buffer(self.width)
        if backend().trace9(self.n,h,self.width,self.encode(x),out):
            raise ValueError('invalid trace kernel input')
        return int.from_bytes(out.raw,'little')

    def direct(self):
        return self.walk(self.seed(),self.total)==self.end

    def lengths(self,blocks):
        if type(blocks)!=int or not 1<=blocks<=min(self.depth,4096):
            raise ValueError('invalid block count')
        h,extra=divmod(self.depth,blocks)
        return tuple(h+(i<extra) for i in range(blocks))

    def schedule(self,blocks):
        # b-1 exact squarings force the last point to have order 2^b.
        if self.k<0 or type(blocks)!=int or not 2<=blocks<=min(self.r-BITS,4096):
            raise ValueError('random check requires a sufficiently large Proth input')
        h=(self.r-BITS+blocks-1)//blocks
        if blocks*h+BITS>self.n:
            raise ValueError('checkpoints would precede initial seed')
        return h

    def produce(self,blocks,random_blocks=None):
        """One ordinary forward run. Return two independent encodings if requested."""
        pos=self.n-self.r
        exact=[]
        for length in self.lengths(blocks):
            exact.append(pos)
            pos+=length
        batch=[]
        if random_blocks is not None:
            h=self.schedule(random_blocks)
            batch=[self.n-BITS-i*h for i in range(random_blocks,-1,-1)]
        prev=0
        x=self.seed()
        saved={}
        for j in sorted(set(exact+batch+[self.total])):
            x=self.walk(x,j-prev)
            saved[j]=self.encode(x)
            prev=j
        if x!=self.end:
            raise ValueError('ordinary endpoint failed')
        return tuple(b''.join(saved[i] for i in part) for part in (exact,batch))

    def exact(self,data,blocks,workers=1):
        """Recompute all links. Only a fully matching chain certifies the prime."""
        lengths=self.lengths(blocks)
        xs=self.values(data,blocks)
        if not xs:
            return False
        if type(workers)!=int or not 1<=workers<=32:
            raise ValueError('worker limit')
        target=xs[1:]+(self.end,)
        if workers==1:
            return tuple(map(self.walk,xs,lengths))==target
        with ThreadPoolExecutor(max_workers=min(workers,blocks)) as pool:
            return tuple(pool.map(self.walk,xs,lengths))==target

    def _aggregate(self,data,xs,weights,window):
        """Internal arithmetic, without the randomness or the unit check."""
        if not self.native or (self.k<<(self.n%64))>=1<<64:
            def side(offset):
                v=1
                for i,c in enumerate(weights):
                    v=v*pow(xs[i+offset],c,self.N)%self.N
                return v
            return side(0),side(1)
        raw=b''.join(c.to_bytes(17,'little') for c in weights)
        out=ct.create_string_buffer(2*self.width)
        if backend().combine_proth(self.n,self.k,self.width,len(weights),window,data,raw,out):
            raise ValueError('invalid contraction')
        return self.values(out.raw,2)

    def random_check(self,data,blocks,window=3):
        """Fresh private weights on immutable bytes. Probabilistic, never a proof."""
        h=self.schedule(blocks)
        if type(window)!=int or not 1<=window<=8:
            raise ValueError('bad window')
        xs=self.values(data,blocks+1)
        if not xs or self.walk(xs[-1],BITS-1)!=self.N-1:
            return False
        weights=tuple(randbits(BITS)+1 for _ in range(blocks-1))+(1,)
        L,R=self._aggregate(data,xs,weights,window)
        # Positive coefficients cover every checkpoint except the already verified tail.
        return gcd(L,self.N)==1 and self.walk(L,h)==R
