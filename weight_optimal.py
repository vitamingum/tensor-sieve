"""Exact worst signed coefficient before the Lucas subtraction, in the range of WEIGHTED.md."""


def worst(n,d,split=True):
    b,r=divmod(n,d)
    if d<8 or d&(d-1) or not n%2 or b<2 or not 0<4*r<d:
        raise ValueError('requires a power of two, odd n and 0 < n mod d < d/4')
    return (3 if split else 9)*(d+2*r+(5 if split else 15))*(1<<(2*b-1))


def saturated(basis):
    """Row sums in the product tensor at the negative endpoint of every balanced radix."""
    d=len(basis)-1
    b=list(basis)+[basis[-1]*t for t in basis[1:]]
    if b[0]!=1 or any(b[i+1]%(2*b[i]) for i in range(d)):
        raise ValueError('need even radices')
    c=[0]*d
    for i in range(d):
        for j in range(d):
            if b[i]*b[j]%b[i+j]:
                raise ValueError('nonintegral product')
            c[(i+j)%d]+=b[i+1]*b[j+1]//(4*b[i+j])
    return c


if __name__=='__main__':
    for split in (False,True):
        c=worst(136279843,2**23,split)
        print('split',split,'max',c,'minimum signed-lift bits',(2*c+1).bit_length())
