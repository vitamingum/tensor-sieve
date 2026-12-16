// Exact character mask and one modular square at Mersenne search sizes.
// No assignments, network, or external data are read.
#include <gmpxx.h>
#include <chrono>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <iomanip>
#include <cstdint>
#include <array>

using Clock=std::chrono::steady_clock;
using Z=mpz_class;

static bool prime(uint32_t p) {
    if(p<2) return false;
    for(unsigned i=2;i<=p/i;i++) if(p%i==0) return false;
    return true;
}
static void trial(uint32_t p) {
    if(!prime(p)||p<13||p>500000000) throw std::invalid_argument("check exponent");
    auto start=Clock::now();
    // Nonzero QR mask B, by (j+1)^2 = j^2 + 2j+1. G=1+2B.
    std::vector<uint64_t> bits((p+63)/64,0);
    uint32_t a=0;
    for(uint32_t j=1;j<=p/2;j++) {
        a+=2*j-1;
        if(a>=p) a-=p;
        bits[a/64]|=uint64_t(1)<<(a%64);
    }
    Z B, G, N=(Z(1)<<p)-1;
    mpz_import(B.get_mpz_t(),bits.size(),-1,sizeof(uint64_t),0,0,bits.data());
    if(mpz_popcount(B.get_mpz_t())!=p/2) throw std::logic_error("QR cardinality");
    G=2*B+1;
    if(G>=N) G-=N;
    if(G>=N || G<1) throw std::logic_error("bad mask");
    auto built=Clock::now();
    Z y=G*G;
    Z v=(y&N)+(y>>p);
    if(v>=N) v-=N;
    long target=p%4==1 ? long(p) : -long(p);
    if((v-target)%N!=0) throw std::logic_error("Gauss identity");
    auto done=Clock::now();
    const unsigned long q=18900000127UL;
    const auto ns=[](auto t){return std::chrono::duration_cast<std::chrono::nanoseconds>(t).count();};
    std::cout<<p<<','<<(p/2)<<','<<target<<','<<std::hex<<std::setw(16)<<std::setfill('0')
             <<G.get_ui()<<std::dec<<','<<mpz_fdiv_ui(G.get_mpz_t(),q)<<','
             <<ns(built-start)<<','<<ns(done-built)<<'\n'<<std::flush;
}

int main(){
    std::cout<<"p,ones_in_B,signed_square,G_low64,G_mod_18900000127,build_ns,check_ns\n";
    for(unsigned p : {13u,23u,31u,61u,127u,521u,1279u,8191u,19937u,86243u,
                      136279841u,150000001u,150005299u}) trial(p);
}
