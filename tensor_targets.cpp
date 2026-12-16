// Conventional independent follow-up on individual generalized Fermat bases.
// Segmented progression. The target test never uses the four-axis matching keys.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <string>
#include <stdexcept>
#include <vector>
using U=uint64_t;
using W=__uint128_t;
struct Mark{U p,next;};
struct Target{U base,factor;};
static constexpr U stride=1ull<<23;
static inline U orbit(U v,U q,U inv){
    for(int k=0;k<22;k++){
        W t=W(v)*v;
        U hi=U(t>>64),b=U(W(U(t)*inv)*q>>64);
        v=hi>=b?hi-b:hi+q-b;
    }
    return v;
}
int main(int argc,char**argv){
    if(argc!=2)return 2;
    unsigned bits=std::stoul(argv[1]);
    if(bits<38||bits>54)return 2;
    U root=1ull<<((bits+1)/2),end=1ull<<(bits-23);
    std::vector<Target> inputs;
    U x;
    while(std::cin>>x)inputs.push_back({x,0});
    if(inputs.empty())return 2;
    auto t=std::chrono::steady_clock::now();
    std::vector<bool> small(root+1);
    std::vector<Mark> marks;
    for(U p=3;p<=root;p+=2)if(!small[p]){
        if(p<=root/p)for(U j=p*p;j<=root;j+=2*p)small[j]=true;
        U u=p-1;
        for(unsigned j=0;j<23;j++)u=(u+(u%2)*p)/2;
        if(u*stride+1==p)u+=p;
        marks.push_back({p,u});
    }
    U nq=0;
    constexpr U block=1ull<<22;
    std::vector<uint8_t> bad(block);
    for(U lo=0;lo<end;lo+=block){
        U hi=std::min(end,lo+block);
        std::fill(bad.begin(),bad.end(),0);
        for(auto& m:marks){
            U j=m.next;
            for(;j<hi;j+=m.p)bad[j-lo]=1;
            m.next=j;
        }
        for(U u=std::max(U(1),lo);u<hi;u++)if(!bad[u-lo]){
            ++nq;
            U q=stride*u+1,v=q-1,inv=1-v+v*v;
            // Both sides use the identical scale R^(1-D).
            U want=q-orbit(1,q,inv);
            for(auto &r:inputs)if(!r.factor&&orbit(r.base%q,q,inv)==want)r.factor=q;
        }
    }
    std::cout<<"base,bound_bits,least_factor\n";
    for(auto r:inputs)std::cout<<r.base<<','<<bits<<','<<r.factor<<'\n';
    auto dt=std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-t);
    std::cerr<<"bits,inputs,primes,ns\n"<<bits<<','<<inputs.size()<<','<<nq<<','<<dt.count()<<'\n';
}
