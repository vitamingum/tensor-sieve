"""Binary contraction of a square tensor. Small cases use direct enumeration.
Inputs to predicted() are for independent checks only.
"""
from math import gcd,prod


def jacobi(a,n):
    if n<=0 or n%2==0:raise ValueError('positive odd denominator')
    a%=n
    result=1
    while a:
        while not a%2:
            a//=2
            if n%8 in (3,5):result=-result
        if a%4==n%4==3:result=-result
        n,a=a,n%a
    return result if n==1 else 0


def require(n,a):
    if n<3 or n%2==0 or jacobi(a,n)!=-1:
        raise ValueError('require odd N>1 and Jacobi(a,N)=-1')


def direct(n,a,m=None):
    """Bit j records the parity of outputs congruent to j modulo m."""
    require(n,a)
    if m is None:m=n
    if m<1:raise ValueError('positive width')
    value=0
    for i in range(1,(n+1)//2):
        u=i*i%n
        value^=(1<<(u%m))^(1<<((a*u%n)%m))
    return value


def progression(n,d,m):
    """The XOR of exponents d,2d,...,N-d in cyclic buckets of width m."""
    if d<1 or n%d or m<1:raise ValueError('divisor and width')
    step=d%m
    count=(n//d-1)%(2*(m//gcd(d,m)))
    if step==1:
        x=(count+1)%m
        return (((1<<m)-1)*(((count+1)//m)%2))^((1<<x)-1)^1
    v=0
    for i in range(1,count+1):v^=1<<((step*i)%m)
    return v


def predicted(n,a,factors,m=None):
    """Given the factorization, predict the folded bits by the local formula."""
    require(n,a)
    if prod(p**e for p,e in factors.items())!=n:raise ValueError('factor product')
    m=m or n
    v=0
    for p,e in factors.items():
        if jacobi(a,p)==-1:
            for j in range(1,e+1):v^=progression(n,n//p**j,m)
    return v


def support(a,factors):
    return sum((p-1)*sum(p**i for i in range(e-1,-1,-2))
               for p,e in factors.items() if jacobi(a,p)==-1)


def fold(v,m):
    if m<=0 or v<0:raise ValueError('nonnegative mask and positive width')
    mask=(1<<m)-1
    out=0
    while v:
        out^=v&mask
        v>>=m
    return out


def factors(n):
    if n<1:raise ValueError('positive n')
    f={}
    k=2
    while k*k<=n:
        while n%k==0:
            f[k]=f.get(k,0)+1
            n//=k
        k=3 if k==2 else k+2
    if n>1:f[n]=1
    return f


def rotate(v,j,m):
    j%=m
    return ((v<<j)&((1<<m)-1))|(v>>(m-j))


def reduced_column(d,m):
    """(1+X^d)^(-1) modulo 1+X+...+X^(m-1), for odd m."""
    if m<3 or not m%2 or gcd(d,m)!=1:raise ValueError('unit required')
    # (1+X^d) sum_{i odd, 1<=i<=m-2} X^(id) = sum_{i=1}^{m-1} X^(id)
    v=sum(1<<(i*d%m) for i in range(1,m,2))
    if v>>(m-1):v^=(1<<m)-1
    return v


def independent(m):
    basis={0:1}
    for d in range(1,(m+1)//2):
        if gcd(d,m)!=1:continue
        v=reduced_column(d,m)
        while v:
            k=v.bit_length()-1
            if k not in basis:
                basis[k]=v
                break
            v^=basis[k]
        if not v:return False
    return True


def recover_residue(n,m,word):
    """Under a single active exponent the rotation is unique."""
    if m<3 or gcd(n,m)!=1:raise ValueError('coprime width >=3')
    hits=[r for r in range(m) if rotate(word^1,r,m)==word^(1<<(n%m))]
    return hits[0] if len(hits)==1 else None


def decode(n,words):
    """Try one-progression decoding. Only a verified nontrivial divisor counts."""
    d,mod=0,1
    for m,word in words:
        g=gcd(n,m)
        if 1<g<n:return g
        if g!=1 or gcd(mod,m)!=1:raise ValueError('invalid modulus list')
        r=recover_residue(n,m,word)
        if r is None:return None
        d+=mod*((r-d)*pow(mod,-1,m)%m)
        mod*=m
        if 1<d<n and n%d==0:return d
        if mod>=n:break
    return None


def widths(n,omega_bound):
    """Choose sufficient prime widths without factoring N.
    Caller must justify an upper bound on Omega(N), counted with multiplicity.
    """
    if n<=2 or n%2==0 or omega_bound<1:raise ValueError('bad parameters')
    t=omega_bound-(omega_bound%2==0)
    bound=n if t==1 else n**(2*t)
    total=1
    m=3
    result=[]
    while total<bound:
        if m>5000:raise ValueError('small study only')
        if gcd(m,n)==1 and factors(m)=={m:1} and (t==1 or independent(m)):
            total*=m
            result.append(m)
        m+=2
    return result


def bound(n):
    """Elementary unconditional bound for odd n, sharpened for Mersennes."""
    if n<3 or not n%2:raise ValueError('odd n >= 3')
    p=n.bit_length()
    lower=3
    if n==(1<<p)-1 and p%2 and factors(p)=={p:1}:
        lower=2*p+1
    k=0
    while n>=lower:
        n//=lower
        k+=1
    return k


def certify(n,a):
    """Factor-free direct demonstration. A valid Jacobi -1 is required."""
    require(n,a)
    if n>10**7:raise ValueError('direct enumeration is only for small examples')
    for m in widths(n,bound(n)):
        if direct(n,a,m)!=progression(n,1,m):return False
    return True
