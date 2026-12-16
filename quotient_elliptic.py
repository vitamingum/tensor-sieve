"""Jump to a failed torsion condition in the field of a known divisor only."""
from math import isqrt
from pairing_witness import Curve,symbol
from elliptic_tensor import ladder
from split_orders import BASE,H,factors
from jump_study import write
from endpoint_study import read

Q=247274277961729


def representation(q,iroot):
    """Recover the sum-of-squares decomposition by Euclidean descent."""
    a,b=q,iroot
    while b*b>q:a,b=b,a%b
    a=isqrt(q-b*b)
    if not a%2:a,b=b,a
    if (a+b)%4!=1:a=-a
    if a*a+b*b!=q or (a+b)%4!=1 or b%2:raise ArithmeticError('sum of squares')
    return a,b


def jump(sign,a):
    if sign not in (1,-1):raise ValueError('model')
    q=Q
    i=pow(BASE,2*H,q)
    if i*i%q!=q-1:raise ArithmeticError('nonfactor')
    u,v=representation(q,i)
    d=a**3+sign*a
    if symbol(d,BASE,H)!=1:raise ValueError('seed does not require vanishing')
    chi=pow(d,(q-1)//2,q)
    if chi==q-1:chi=-1
    if chi not in (-1,1):raise ArithmeticError('bad twist')
    group=q+1-2*u*chi
    E=Curve(q,d,i)
    E.A=sign*d*d
    S=(d*a,d*d,1)
    if E.mul(group,S) is not None:raise ArithmeticError('bad group order')
    order=group
    for p in factors(group):
        while order%p==0 and E.mul(order//p,S) is None:order//=p
    if E.mul(order,S) is not None or any(E.mul(order//p,S) is None for p in factors(order)):
        raise ArithmeticError('bad point order')
    out=dict(sign=sign,seed=a,q=q,u=u,v=v,chi=chi,group=group,order=order)
    for exponent,name in [(2*H-1,'intermediate'),(2*H,'endpoint')]:
        k=pow(BASE,exponent,order)
        P=E.affine(E.mul(k,S))
        if P is None:raise ArithmeticError('no obstruction')
        X,Z=ladder(k,(a,1),q,sign==1)[0]
        val=P[0]*pow(d,-1,q)%q
        if not Z or (X-val*Z)%q:raise ArithmeticError('Kummer mismatch')
        out[name+'_scalar']=k
        out[name]=val
    return out


if __name__=='__main__':
    rows=[]
    for r in read('factor_ladder'):
        j=jump(int(r['sign']),int(r['seed']))
        for k in ('intermediate','endpoint'):
            if int(r[k])!=j[k]:raise ArithmeticError('full walk mismatch')
        rows.append(j)
        print(j)
    write('tensor_jump',rows)
