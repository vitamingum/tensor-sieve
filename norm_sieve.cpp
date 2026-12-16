// GFN b^(2^22)+1. Independently sieve every possible prime divisor through 2^44.
// The special basis eliminates a per-input Montgomery conversion.
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <algorithm>
#include <string>
using U=uint64_t;
using W=__uint128_t;
using Clock=std::chrono::steady_clock;
constexpr unsigned m=22;
constexpr U stride=U(2)<<m;
constexpr unsigned first=46075;
constexpr unsigned count=256;
constexpr unsigned umax=1u<<21;

static U pow2mod(U x,U q){
    for(unsigned i=0;i<m;i++) x=(W(x)*x)%q;
    return x;
}
static U sq(U a,U q,U inv){
    W v=W(a)*a;
    U j=U(v)*inv;
    U hi=U(v>>64),sub=U((W(j)*q)>>64);
    return hi>=sub ? hi-sub : hi+q-sub;
}
static U block(U a,U q,U inv){
    for(unsigned i=0;i<m;i++) a=sq(a,q,inv);
    return a;
}
static std::vector<U> primes(){
    // The largest q is just above 2^44. sqrt(q) < 2^22+1.
    constexpr unsigned root=(1u<<22);
    std::vector<unsigned char> small(root+1),mark(umax+1);
    for(unsigned p=3;p<=root;p+=2){
        if(small[p]) continue;
        if(p<=root/p) for(unsigned i=p*p;i<=root;i+=p+p) small[i]=1;
        // Solve 2^23 u = -1 modulo p with 23 divisions by two modulo p.
        unsigned a=p-1;
        for(unsigned j=0;j<=m;j++) a=(a+(a%2)*p)/2;
        for(unsigned i=a;i<=umax;i+=p) mark[i]=1;
    }
    std::vector<U> out;
    for(unsigned i=1;i<=umax;i++) if(!mark[i]) out.push_back(stride*i+1);
    return out;
}
using Hits=std::vector<std::pair<U,U>>;
template<unsigned method>
static Hits sieve(const std::vector<U>& qs){
    Hits hits;
    for(U q:qs){
        U h=q-1,inv=1-h+h*h;
        if(q*inv!=1) throw std::logic_error("bad inverse");
        U target=q-1,scale=0;
        if constexpr(method==1){
            scale=(W(1)<<64)%q;
            target=q-scale;
        }
        if constexpr(method==2) target=q-block(1,q,inv);
        for(unsigned j=0;j<count;j++){
            U a=first+2*j;
            if(a%3==0) continue;
            U b=a<<17;
            U v;
            if constexpr(method==0) v=pow2mod(b,q);
            if constexpr(method==1) v=block((W(b)*scale)%q,q,inv);
            if constexpr(method==2) v=block(b%q,q,inv);
            if(v==target) hits.emplace_back(a,q);
        }
    }
    return hits;
}
static long long delta(Clock::time_point t){
    return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-t).count();
}
int main(){
    auto t=Clock::now();
    auto qs=primes();
    auto setup=delta(t);
    std::cerr<<"rep,primes,setup_ns,direct_ns,scaled_ns,shared_ns\n";
    Hits ref;
    for(unsigned rep=0;rep<3;rep++){
        std::array<long long,3> times{};
        for(unsigned i=0;i<3;i++){
            unsigned method=(i+rep)%3;
            t=Clock::now();
            auto hits=method==0 ? sieve<0>(qs) : method==1 ? sieve<1>(qs) : sieve<2>(qs);
            times[method]=delta(t);
            if(!i&&!rep) ref=hits;
            if(hits!=ref) throw std::logic_error("sieve mismatch");
        }
        std::cerr<<rep<<','<<qs.size()<<','<<setup<<','<<times[0]<<','<<times[1]<<','<<times[2]<<'\n';
    }
    std::cout<<"a,b,q,u\n";
    for(auto [a,q]:ref) std::cout<<a<<','<<(a<<17)<<','<<q<<','<<((q-1)/stride)<<'\n';
}
