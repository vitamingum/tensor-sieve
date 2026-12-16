"""A fixed composite making the random check sharp. No primality of either factor assumed."""
from math import gcd
from projected_links import BITS,Projection


def false_data(native=False,penultimate=1):
    """The last point has order 2^128. One preselected odd weight hides the error."""
    h,b=128,1411
    A=b<<h
    u,v=A+1,A**4-A**3+A*A-A+1
    p=Projection(5*h,b**5,native)
    if u*v!=p.N or gcd(u,v)!=1:
        raise ArithmeticError('bad factors')
    x=pow(3,(u-1)>>BITS,u)
    y=pow(13,(v-1)>>BITS,v)
    T=x+u*((y-x)*pow(u,-1,v)%v)
    if pow(T,1<<(BITS-1),p.N)!=p.N-1:
        raise ArithmeticError('bad terminal point')
    ell=p.schedule(3)
    e=pow((1<<ell)-penultimate,-1,1<<BITS)
    z=pow(T,e,p.N)
    return p,(1,1,z,T)


def test_weights(p,xs,c1):
    data=b''.join(map(p.encode,xs))
    L,R=p._aggregate(data,xs,(71,c1,1),3)
    return gcd(L,p.N)==1 and p.walk(L,p.schedule(3))==R


if __name__=='__main__':
    p,xs=false_data()
    print('Composite bits, depth, segment, passes weights 1 and 2',
          p.N.bit_length(),p.r,p.schedule(3),test_weights(p,xs,1),test_weights(p,xs,2))
