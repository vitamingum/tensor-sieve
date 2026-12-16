"""Exact trace norms, Frobenius orbit tests, and certificates with small inputs.
Polynomials are sequences in ascending degree. See NORMS.md for the proofs.
"""
from math import comb, gcd, isqrt
from quarter_proth import cube_case, sufficient


def trim(a):
    while a and not a[-1]:
        a.pop()
    return a


def down(h, modulus=None):
    """h(sqrt(X+2)) * h(-sqrt(X+2)), using only integral operations."""
    a = [0]*len(h)
    for parity, sign in ((0,1),(1,-1)):
        part = h[parity::2]
        for i,u in enumerate(part):
            for j,v in enumerate(part):
                a[i+j+parity] += sign*u*v
    out = [0]*len(a)
    for i,u in enumerate(a):
        for k in range(i+1):
            out[k] += (u*comb(i,k)) << (i-k)
    return [v % modulus for v in out] if modulus else out


def norm(j,h,modulus=None):
    if j < 1 or not h or (modulus is not None and modulus < 2):
        raise ValueError('bad norm parameters')
    for _ in range(j):
        h = down(h, modulus)
    return h[0]


def check_parameters(n,k,r):
    if (k <= 0 or k%2 == 0 or not sufficient(n,k.bit_length(),r)
            or r < 3 or cube_case(n,k)):
        raise ValueError('signed divisor exclusion required')
    return (k<<n)+1


def check_norm(n,k,r,h):
    """Only True certifies. A failed witness is inconclusive."""
    N = check_parameters(n,k,r)
    if isqrt(N)**2 == N:
        return False
    R = norm(r-2,h,N*N)
    return R%N == 0 and gcd(R//N,N) == 1


def rem(a,b,N):
    """Remainder over Z/NZ by a monic polynomial b."""
    assert b[-1] == 1
    a = trim([x % N for x in a])
    while len(a) >= len(b):
        offset = len(a)-len(b)
        c = a[-1]
        for i,u in enumerate(b):
            a[offset+i] = (a[offset+i]-c*u) % N
        trim(a)
    return a


def kernel_degree(j,h,N):
    """Return (common nullity at all q|N, None) or (None, proper divisor)."""
    if j < 1 or N < 3 or len(h)<2 or h[-1] != 1:
        raise ValueError('use a nonconstant monic polynomial')
    a = [x % N for x in h]
    b = rem([0,1],a,N)
    for _ in range(j):
        c = [-2]+[0]*max(0,2*len(b)-2)
        for i,u in enumerate(b):
            for l,v in enumerate(b):
                c[i+l] += u*v
        b = rem(c,a,N)
    while b:
        d = gcd(b[-1],N)
        if d > 1:
            return None,d
        inv = pow(b[-1],-1,N)
        b = [(u*inv) % N for u in b]
        a,b = b,rem(a,b,N)
    return len(a)-1,None


def check_kernel(n,k,r,h,extra=0):
    """Return 'prime', 'unresolved', or a proper divisor. No prime assumption."""
    N = check_parameters(n,k,r)
    if extra < 0:
        raise ValueError('nonnegative extra depth required')
    degree, divisor = kernel_degree(r-2+extra,h,N)
    if divisor:
        return divisor
    return 'prime' if degree % (2 << extra) else 'unresolved'


def odd_part_gcd(A,B):
    g = gcd(A,B)
    if not g:
        raise ValueError('two zero norms')
    return g//(g & -g)


def classify_norm_gcd(j,H):
    """Requires H to be the odd part of a gcd of nonzero depth-j norms.
    For untrusted inputs use collision(), which constructs the norms.
    """
    if j < 1 or H <= 0 or H%2 == 0:
        raise ValueError('bad gcd parameters')
    C = 1 << (j+2)
    if H == 1:
        return 'unit'
    sign = 1 if H%C == 1 else -1
    if H%C != sign%C:
        raise ValueError('impossible norm gcd')
    if isqrt(H)**2 == H:
        return 'square'
    if H < (C-1)**2:
        return 'prime-small'
    if H >= (C-1)**3:
        return 'unresolved'
    L = (sign*H-1)//C
    for s in range(L%C-2*C, 2*C, C):
        D = s*s-4*((L-s)//C)
        if D<0:
            continue
        z = isqrt(D)
        if z*z == D and (z+s)%2 == 0:
            x = abs(1+C*((s+z)//2))
            if 1 < x < H and H%x == 0:
                return 'split'
    return 'prime-cube'


def collision(j,a,b):
    A,B = norm(j,a),norm(j,b)
    if not A or not B:
        raise ValueError('use nonzero norms')
    H = odd_part_gcd(A,B)
    return H,classify_norm_gcd(j,H)


def graph_norm(j,a,b,modulus=None):
    """Norm of X-a-b F_{j-1}(X) by elimination in Z[s]/(s^2-2). j>=2."""
    if j<2 or (modulus is not None and modulus < 2):
        raise ValueError('bad graph parameters')
    for _ in range(j-1):
        a,b = a*a+2*b*b-2,2*a*b
        if modulus:
            a,b = a%modulus,b%modulus
    R = a*a-2*(b-1)**2
    return R%modulus if modulus else R


def check_graph(n,k,r,a,b):
    N = check_parameters(n,k,r)
    return gcd(graph_norm(r-2,a,b,N),N)>1


def quadratic_norm(j,s,t,modulus):
    """Norm of X^2-sX+t, by simultaneous trace and product."""
    for _ in range(j):
        ss = s*s
        s,t = (ss-2*t-4)%modulus, ((t+2)**2-2*ss)%modulus
    return t


def check_quadratic(n,k,r,s,t):
    N = check_parameters(n,k,r)
    if gcd(s,N)!=1:
        raise ValueError('the linear coefficient must be a unit')
    return gcd(quadratic_norm(r-2,s,t,N),N)>1
