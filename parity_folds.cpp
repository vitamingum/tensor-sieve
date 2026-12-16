// Compute eight projections directly without materializing the N-bit tensor.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <numeric>
using U=std::uint64_t;
using Clock=std::chrono::steady_clock;
template<unsigned M>
static void step(U& mask,U r){mask^=U(1)<<(r%M);}
static void scan(unsigned p){
    const U n=(U(1)<<p)-1;
    U masks[8]={},r=0;
    const unsigned sizes[8]={3,5,7,11,13,17,19,23};
    auto start=Clock::now();
    for(U x=1;x<=n/2;x++){
        r+=2*x-1;
        if(r>=n)r-=n;
        if(!r)continue; // both contributions would be at zero
        step<3>(masks[0],r); step<5>(masks[1],r);
        step<7>(masks[2],r); step<11>(masks[3],r);
        step<13>(masks[4],r); step<17>(masks[5],r);
        step<19>(masks[6],r); step<23>(masks[7],r);
    }
    for(unsigned i=0;i<8;i++){
        U m=sizes[i],raw=masks[i];
        // Negation pairs a nonzero r with n-r.
        for(U j=0;j<m;j++)if((raw>>j)&1)masks[i]^=U(1)<<((n-j)%m);
    }
    auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start).count();
    for(unsigned i=0;i<8;i++)std::cout<<p<<','<<sizes[i]<<','<<masks[i]<<','<<ns<<'\n';
}
int main(){
    std::cout<<"p,width,mask,total_ns_for_eight\n";
    for(unsigned p:{11u,13u,17u,19u,23u,29u,31u})scan(p);
}
