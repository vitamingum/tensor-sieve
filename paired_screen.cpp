// Screen both neighbors of 9*2^(6k+3) using a segmented prime sieve.
// Fixed upper bound 10^9 keeps residue products inside uint64_t.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>
using U=uint64_t;
static U center(U p,U h){
    U x=2,r=9%p;
    while(h){
        if(h&1)r=(r*x)%p;
        x=x*x%p;
        h>>=1;
    }
    return r;
}
int main(){
    constexpr U cap=1000000000,step=1<<20,first=22833364,count=38;
    std::vector<U> params;
    for(U k=first;k<first+32;k++)params.push_back(k);
    std::vector<U> primes,hitMinus(count),hitPlus(count);
    for(U i=2;i<=50000;i++){
        bool prime=true;
        for(U p:primes){
            if(p*p>i)break;
            if(i%p==0){prime=false;break;}
        }
        if(prime)primes.push_back(i);
    }
    // Append the first six further pairs surviving trial factors through 50,000.
    for(U k=first+32;params.size()<count;k++){
        bool ok=true;
        for(U p:primes){
            U x=center(p,6*k+3);
            if(x==1 || x==p-1){ok=false;break;}
        }
        if(ok)params.push_back(k);
    }
    std::vector<unsigned char> sieve(step);
    U total=0;
    for(U lo=0;lo<=cap;lo+=step){
        const U hi=std::min(lo+step,cap+1);
        std::fill(sieve.begin(),sieve.end(),1);
        for(U p:primes){
            if(p*p>=hi)break;
            for(U j=std::max(p*p,((lo+p-1)/p)*p);j<hi;j+=p)sieve[j-lo]=0;
        }
        for(U p=std::max(lo,U(2));p<hi;p++)if(sieve[p-lo]){
            total++;
            U t=center(p,6*first+3);
            for(U i=0;i<count;i++){
                if(i>=32){
                    if(hitMinus[i] && hitPlus[i])continue;
                    t=center(p,6*params[i]+3);
                }
                if(t==1 && !hitMinus[i])hitMinus[i]=p;
                if(t==p-1 && !hitPlus[i])hitPlus[i]=p;
                t=(t*64)%p;
            }
        }
    }
    std::cout<<"k,h,max_factor_checked,primes_checked,minus_factor,plus_factor\n";
    for(U i=0;i<count;i++)std::cout<<params[i]<<','<<6*params[i]+3<<','<<cap<<','<<total
                               <<','<<hitMinus[i]<<','<<hitPlus[i]<<'\n';
}
