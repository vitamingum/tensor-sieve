// Recheck 64 pairs through 2^24, and the first pair through 2^30.
// Bounded segmented sieve plus independent modular exponentiation.
#include <algorithm>
#include <iostream>
#include <vector>
#include <cstdint>
using U=std::uint64_t;
static U power2(U n,U p){
    U u=1,b=2;
    while(n){
        if(n&1)u=u*b%p;
        b=b*b%p;
        n>>=1;
    }
    return u;
}
int main(){
    constexpr U start=136279843,limit=U(1)<<30,block=U(1)<<19;
    U least[64][2]={},count=0;
    std::vector<U> primes;
    for(U p=3;p*p<=limit;p+=2){
        bool isprime=true;
        for(U f:primes){
            if(f*f>p)break;
            if(!(p%f)){isprime=false;break;}
        }
        if(isprime)primes.push_back(p);
    }
    for(U lo=1;lo<limit;lo+=2*block){
        std::vector<unsigned char> mark(block);
        for(U p:primes){
            U u=std::max(p*p,(lo+p-1)/p*p);
            if(!(u&1))u+=p;
            for(U j=(u-lo)/2;j<block;j+=p)mark[j]=1;
        }
        for(U i=0;i<block;++i){
            if(mark[i])continue;
            U p=lo+2*i;
            if(p<3)continue;
            ++count;
            U z=9*power2(start,p)%p;
            unsigned length=(p<=(1<<24)?64:1);
            for(unsigned j=0;j<length;++j){
                if(z==1&&!least[j][0])least[j][0]=p;
                if(z==p-1&&!least[j][1])least[j][1]=p;
                z=(z<<30)%p;
            }
        }
    }
    std::cout<<"n,limit,minus,plus\n";
    for(unsigned j=0;j<64;++j)
        std::cout<<start+30*j<<','<<(j?(1<<24):limit)<<','<<least[j][0]<<','<<least[j][1]<<'\n';
    std::cerr<<"odd primes tested on the first pair: "<<count<<'\n';
}
