// Local prime-divisor search for 9*2^136279843-1. One odd-prime sieve block at a time.
#include <cstdint>
#include <algorithm>
#include <chrono>
#include <iostream>
#include <stdexcept>
#include <vector>
using U=uint64_t;
using W=__uint128_t;
constexpr U n=136279843;
static U inverse(U p){
    U v=(3*p)^2;
    for(int i=0;i<4;++i)v*=2-p*v;
    return v;
}
static U square(U a,U p,U inv){
    W w=W(a)*a;
    U t=U((W(U(w)*inv)*p)>>64),u=U(w>>64);
    return u>=t?u-t:u+p-t;
}
static U residue(U p){
    // x=2^(64-e). A Montgomery square doubles e. Modular halving appends one.
    constexpr U tot=n+64, left=22, leading=tot>>left;
    U a=U(1)<<(64-leading);
    if(a>=p)a%=p;
    U v=inverse(p);
    for(int j=left-1;j>=0;--j){
        a=square(a,p,v);
        if((tot>>j)&1)a=(a+(a&1)*p)>>1;
    }
    return a;
}
static U direct(U p){
    U a=9%p,b=2;
    for(U e=n;e;e>>=1){
        if(e%2)a=W(a)*b%p;
        b=W(b)*b%p;
    }
    return a;
}
int main(int argc,char**argv){
    if(argc!=3)throw std::invalid_argument("supply consecutive power-of-two bounds");
    int start=std::stoi(argv[1]),end=std::stoi(argv[2]);
    if(start<2||start>=end||end>38)throw std::invalid_argument("range");
    constexpr U width=1<<18;
    std::vector<U> primes;
    for(U p=3;p*p<(U(1)<<end);p+=2){
        bool ok=true;
        for(U q:primes){
            if(q*q>p)break;
            if(p%q==0){ok=false;break;}
        }
        if(ok)primes.push_back(p);
    }
    std::cout<<"low,high,primes,eligible,controls,least_factor,seconds\n";
    for(int k=start;k<end;++k){
        U lo=U(1)<<k,hi=2*lo;
        U count=0,eligible=0,controls=0,factor=0;
        auto t=std::chrono::steady_clock::now();
        for(U L=lo+1;L<hi;L+=2*width){
            U len=std::min(width,(hi+1-L)/2);
            std::vector<unsigned char> marked(len);
            for(U p:primes){
                if(p*p>=L+2*len)break;
                U z=std::max(p*p,(L+p-1)/p*p);
                if(z%2==0)z+=p;
                for(U i=(z-L)/2;i<len;i+=p)marked[i]=1;
            }
            for(U i=0;i<len;++i){
                if(marked[i])continue;
                U p=L+2*i;
                ++count;
                if((p&7)!=1 && (p&7)!=7)continue;
                ++eligible;
                U a=residue(p);
                if(p<(1<<20)||eligible%65537==1||a==9){
                    if(W(a)*direct(p)%p!=9%p)throw std::logic_error("Montgomery mismatch");
                    ++controls;
                }
                if(a==9%p&&!factor)factor=p;
            }
        }
        std::cout<<lo<<','<<hi<<','<<count<<','<<eligible<<','<<controls<<','<<factor<<','
                 <<std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count()<<std::endl;
        if(factor)break;
    }
}
