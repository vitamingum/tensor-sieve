"""Print checked witnesses for a small example, or the public record seed only."""
import argparse
from itertools import islice
from pairing_witness import find,parameters,point,seeds,worker
from pairing_check import check
from split_orders import BASE,H,check_one,verify


def three(x,h,attempts=12):
    shape,N,m,F=parameters(x,h)
    if 3 not in shape:raise ValueError('3 must divide x')
    # 3 reproduces the 2-seed pairing after the even cofactor kills 2-torsion.
    choices=(a for a in seeds(x,h,two=False) if a!=3)
    for a in islice(choices,attempts):
        try:w=worker(x,h,a,3)
        except (ValueError,ArithmeticError):continue
        if check_one(N,3,shape[3],w):return a,w
    return None


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('x',type=int,nargs='?',default=156)
    parser.add_argument('h',type=int,nargs='?',default=4)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--three',action='store_true',help='Check only the 3-component')
    mode.add_argument('--record-seed',action='store_true',help='Use the fixed large candidate, seed only')
    args=parser.parse_args()
    if args.record_seed:
        a=next(seeds(BASE,H))
        d,(X,Y,_)=point(a)
        print(f'x={BASE}, h={H}, a={a}, d={d}, S=({X}, {Y})')
        q=247274277961729
        if pow(BASE,4*H,q)!=q-1:raise ArithmeticError('factor mismatch')
        print(f'The later grid search proves this example composite. Verified factor {q:,}.')
        return
    x,h=args.x,args.h
    try:ps,N,m,F=parameters(x,h)
    except ValueError as err:parser.error(str(err))
    if args.three:
        if 3 not in ps:parser.error('3 must divide x')
        z=three(x,h)
        if z is None:print('No witness found. Inconclusive.');return
        a,w=z
        print(f'a={a}, w_3={w}, order=3^{ps[3]}')
        print('Only the 3-component was checked. No primality claim.')
        return
    z=find(x,h,limit=512)
    if z is None:print('No witness found. Inconclusive.');return
    attempt,a,(X,Y),W,ws=z
    u=X*pow(a**3-a,-1,N)%N
    if not (verify(x,h,ws) and check(x,h,u) and check(x,h,a,False)):
        raise ArithmeticError('independent certificate check failed')
    print(f'x={x}, h={h}, seed={a}, projected coordinate={u}')
    print(f'pairing={W}')
    for p,w in ws.items():print(f'w_{p}={w}, order={p}^{ps[p]}')
    print('Both the split-order and coordinate checks certify primality.')


if __name__=='__main__':main()
