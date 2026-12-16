"""One trace and two signs. Exact determinant and rank-one witness identities.
The cheap seed depends on k alone. Evaluating the determinant still costs n-2
iterated squares at double width. See GENERATOR.md for the scope of the result.
"""
from dataclasses import dataclass
from math import gcd,isqrt


def trace(k, a, modulus=None):
    """V_k(a) with V_0=2, V_1=a. Binary doubling at optional modulus."""
    if k < 0:
        raise ValueError('nonnegative trace index required')
    x,y = 2,a
    for bit in bin(k)[2:]:
        z = x*y-a
        x,y = (x*x-2,z) if bit=='0' else (z,y*y-2)
        if modulus is not None:
            x,y = x%modulus,y%modulus
    return x


def iterate(w, steps, modulus):
    if steps < 0:
        raise ValueError('nonnegative depth required')
    for _ in range(steps):
        w=(w*w-2)%modulus
    return w%modulus


def ks(n,limit):
    """All admissible k up to a user limit, no candidate-sized arithmetic."""
    if n<3 or limit<1:
        raise ValueError('invalid range')
    hi = min(limit, (1 << n)-3) if n <= limit.bit_length()+1 else limit
    inv = pow(2,-n,231)
    for residue in (39,60):
        first = residue*inv%231
        if not first%2:
            first += 231
        yield from range(first,hi+1,462)


def admissible(n,k):
    return (n>=3 and k>0 and k%2==1 and (k+2).bit_length()<=n
            and k*pow(2,n,231)%231 in (39,60))


@dataclass(frozen=True)
class Output:
    n: int
    k: int
    seed: int
    level: int
    root: int
    residue: int
    support: int

    def signs(self):
        m=self.k<<self.n
        return tuple(e for e in (-1,1) if self.support%(m+e)==0)

    def certificates(self):
        return tuple(((self.k<<self.n)+e,self.root%((self.k<<self.n)+e))
                     for e in self.signs())


def generate(n,k,level=None):
    """No primality, Jacobi or factoring oracle. Retain any desired checkpoint."""
    if not admissible(n,k):
        raise ValueError('not an admissible family member')
    if level is None:
        level=n-2
    if not 1<=level<=n-2:
        raise ValueError('invalid level')
    m = k<<n
    B = m*m-1
    w = trace(k,9,B)
    u = iterate(w,n-2-level,B)
    R = iterate(u,level,B)
    H = gcd(R,B)
    if H not in (1,m-1,m+1,B):
        raise ArithmeticError('unexpected support')
    return Output(n,k,w,level,u,R,H)


def verify(n,k,sign,level,root):
    """Untrusted scalar witness. Enforce either size or an available divisor lemma."""
    if not admissible(n,k) or sign not in (-1,1) or not 1<=level<=n-2:
        return False
    N = (k<<n)+sign
    C = 1<<(level+2)
    if N >= (C-1)**2:
        from quarter_proth import sufficient,cube_case
        if not sufficient(n,k.bit_length(),level+2) or cube_case(n,k):
            return False
        if sign==-1 and n%2==0 and isqrt(k)**2==k:
            return False
    return iterate(root,level,N)==0


def projector(j,w,N):
    """Dense reference in ascending powers. Only for exact small matrix tests."""
    from tensor_loss import tower
    if not 1<=j<=6 or N<=2 or not N%2:
        raise ValueError('small levels over odd rings only')
    F=tower(j)[-1]
    Q=[1]
    for c in F[-2:0:-1]:
        Q.append((c+w*Q[-1])%N)
    if (F[0]+w*Q[-1])%N:
        raise ValueError('not a root')
    derivative=0
    for u in Q:
        derivative=(w*derivative+u)%N
    scale=pow(derivative,-1,N)
    return [a*scale%N for a in reversed(Q)]


def sign_projector(m,H):
    """(I - m S)/2 with S the swap. Acts on both signs without factoring H."""
    if H<=1 or not H%2 or (m*m-1)%H:
        raise ValueError('need an odd divisor of m^2-1')
    u=(H+1)//2
    v=(-m*u)%H
    return [[u,v],[v,u]]


def joint_projector(n,k):
    """Small dense model of the two multiplication tensors on their common support."""
    from tensor_loss import tower,matrix
    if not 3<=n<=8:
        raise ValueError('use only small tensor fixtures')
    out=generate(n,k)
    H=out.support
    if H==1:
        return []
    A=sign_projector(k<<n,H)
    e=projector(n-2,out.seed,H)
    T=matrix(tower(n-2)[-1],e)
    return [[(s*t)%H for s in sr for t in tr] for sr in A for tr in T]


def constant(t,level=None):
    """9*2^(30t+13) +/- 1. Return every prime member together with a trace witness."""
    if t<0:
        raise ValueError('nonnegative index required')
    return generate(30*t+13,9,level).certificates()
