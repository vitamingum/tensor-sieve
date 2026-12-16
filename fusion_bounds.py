"""Exact integer checks for a lower bound on worst-case, centered coefficient lifts."""
from math import prod


def target_bound(depth):
    """Lower bound on the number of < 2^60 fields at the 2^22-point record layout."""
    if not 1<=depth<=10:
        raise ValueError(depth)
    d=2**22
    n=136279843
    # M^(1/d) > 2^32 * 7/5. The geometric mean of weights exceeds 12/5.
    assert 256*(n-32*d)>125*d and 2**125 * 5**256 > 7**256
    assert d>=128 and 2**127 * 3**126 * 5**256 > 12**256
    k=2**depth
    # The centered modulus must exceed 2*(theta*L/2-1)^k/L.
    num=2*(2**32*7*12*d-50)**k * 5
    den=50**k*12*d
    return ((num//den).bit_length()+59)//60


def range_for(n,l,depth):
    d=1<<l
    cap=1<<((n+d-1)//d+1)
    for _ in range(depth):
        cap=6*d*cap*cap+2
    return cap


def requirements(fields,depth):
    n,l=fields[0][:2]
    cap=range_for(n,l,depth)
    modulus=1
    for i,row in enumerate(fields,1):
        modulus*=row[2]
        if modulus>4*cap:
            return i,modulus.bit_length()
    raise ValueError('insufficient fields')


def recover(residues,ps):
    """Small exact model of the fixed-point quotient used in deep_fusion.cpp."""
    P=prod(ps)
    bs=[(r*pow(P//p,-1,p))%p for p,r in zip(ps,residues)]
    total=sum((b*((1<<112)//p))>>64 for p,b in zip(ps,bs))
    return sum((P//p)*b for b,p in zip(bs,ps))-P*((total+(1<<47))>>48)


if __name__=='__main__':
    from weight_fields import verify
    rows=verify('deep')
    print('depth  minimum_fields  used_fields  product_bits')
    for depth in range(1,11):
        print(depth,target_bound(depth),*requirements(rows,depth))


def input_bound(energy,d,depth):
    """Shared 60-bit fields required by a symmetric lift for this individual input."""
    from math import isqrt
    a=max(0,isqrt(energy)-1)
    lower=2*max(0,a**(1<<depth)-1)//(6*isqrt(d-1)+6)
    return (lower.bit_length()+59)//60


def volume_words(n,depth):
    """Strict floor on aggregate 60-bit coordinates for any field basis, D>=16."""
    return (((1<<depth)-1)*(n+3))//60+1
