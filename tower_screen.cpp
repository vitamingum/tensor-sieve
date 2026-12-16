// Compare a necessary condition at the second level with an ordinary base-3
// probable-prime test and full deterministic Lucas-Lehmer. No factors supplied.
#include <gmpxx.h>
#include <array>
#include <chrono>
#include <iostream>
#include <stdexcept>
using Z=mpz_class;
using Clock=std::chrono::steady_clock;

template<int method>
bool test(unsigned n) {
    Z N=(Z(1)<<n)-1, x=3, target=9, hi, t;
    unsigned steps=n;
    if constexpr(method==1) {
        x=target=(Z(1)<<((n+1)/2))+2;
        steps=n-1;
    }
    if constexpr(method==2) {
        x=4;
        target=0;
        steps=n-2;
    }
    for(unsigned j=0;j<steps;++j) {
        t=x*x;
        mpz_fdiv_q_2exp(hi.get_mpz_t(),t.get_mpz_t(),n);
        mpz_fdiv_r_2exp(x.get_mpz_t(),t.get_mpz_t(),n);
        x+=hi;
        if constexpr(method==2) {
            x-=2;
            if(x<0) x+=N;
        }
        if(x>=N) x-=N;
    }
    return x==target;
}

int main() {
    std::cout<<"n,repeat,prp_ns,tower_ns,ll_ns,prp_pass,tower_pass,ll_prime\n";
    for(unsigned rep=0;rep<3;++rep) {
        for(unsigned n=13;n<=4096;n+=2) {
            bool prime=true;
            for(unsigned d=3;d*d<=n;d+=2) if(n%d==0) {prime=false; break;}
            if(!prime) continue;
            std::array<long long,3> times{};
            std::array<bool,3> ok{};
            for(unsigned j=0;j<3;j++) {
                const unsigned i=(rep+j+n/2)%3;
                auto begin=Clock::now();
                ok[i]=i==0?test<0>(n):(i==1?test<1>(n):test<2>(n));
                times[i]=std::chrono::duration_cast<std::chrono::nanoseconds>(
                    Clock::now()-begin).count();
            }
            if(ok[2] && (!ok[0] || !ok[1])) throw std::runtime_error("False rejection");
            std::cout<<n<<','<<rep;
            for(auto time:times) std::cout<<','<<time;
            for(auto bit:ok) std::cout<<','<<bit;
            std::cout<<'\n';
        }
    }
}
