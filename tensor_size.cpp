// A lazy modular multiplication tensor, with a fully materialized binary
// modulus. The three axes are the residues 0,...,N-1.
#include <gmpxx.h>
#include <chrono>
#include <array>
#include <iostream>
#include <stdexcept>
#include <utility>

using Z=mpz_class;
using U=unsigned long;
using Clock=std::chrono::steady_clock;
static_assert(sizeof(U)>=8,"requires 64-bit indices for bit positions");

class ModularTensor {
    Z n;
public:
    ModularTensor(U multiplier, U shift):n(multiplier){
        n<<=shift;
        --n;
        if(n<2)throw std::invalid_argument("invalid modulus");
    }
    const Z& modulus()const{return n;}
    bool at(Z a,const Z& b,const Z& c)const{
        if(a<0 || b<0 || c<0 || a>=n || b>=n || c>=n)
            throw std::out_of_range("coordinate");
        a*=b;
        mpz_mod(a.get_mpz_t(),a.get_mpz_t(),n.get_mpz_t());
        return a==c;
    }
};
static void check(){
    for(U n=2;n<=40;n++){
        ModularTensor T(n+1,0);
        for(U a=0;a<n;a++)for(U b=0;b<n;b++)for(U c=0;c<n;c++)
            if(T.at(a,b,c)!=(a*b%n==c))throw std::logic_error("bad entry");
        try{T.at(n,1,0);throw std::logic_error("accepted invalid index");}
        catch(const std::out_of_range&){}
    }
}
struct Case {U digits,j,h;};
static void sample(Case s, U rep){
    auto start=Clock::now();
    ModularTensor T(s.j,s.h);
    auto end=Clock::now();
    const auto& n=T.modulus();
    U bits=mpz_sizeinbase(n.get_mpz_t(),2);
    U limbs=mpz_size(n.get_mpz_t());
    // Read back the stored representation outside the timed constructor.
    // j*2^h-1 has h low ones, with j-1 in the high part.
    if(mpz_scan0(n.get_mpz_t(),0)!=s.h || (n>>s.h)!=s.j-1 || !T.at(2,3,6) || T.at(2,3,7))
        throw std::logic_error("bad modulus");
    // A full-width position and a small multiplier. Their product is N+1.
    // Move the scratch value into at() to avoid retaining another large copy.
    Z a=1, b=s.j, c=1;
    mpz_realloc2(a.get_mpz_t(),bits+2*GMP_NUMB_BITS);
    a<<=s.h;
    auto begin_query=Clock::now();
    bool ok=T.at(std::move(a),b,c);
    auto end_query=Clock::now();
    if(!ok)throw std::logic_error("failed wrap");
    auto ns=[](auto t,auto u){return std::chrono::duration_cast<std::chrono::nanoseconds>(u-t).count();};
    std::cout<<s.digits<<','<<s.j<<','<<s.h<<','<<rep<<','<<bits<<','<<(bits+7)/8<<','
             <<limbs*sizeof(mp_limb_t)<<','<<ns(start,end)<<','<<ns(begin_query,end_query)<<','<<ok<<std::endl;
}
int main(){
    check();
    constexpr std::array<Case,3> cases={{{10000000,213,33219272},
                                          {100000000,111,332192802},
                                          {1000000000,441,3321928085UL}}};
    std::cout<<"digits,j,h,repeat,bits,payload_bytes,limb_bytes,setup_ns,wrap_query_ns,verified\n";
    for(U rep=0;rep<9;rep++)for(U i=0;i<3;i++)sample(cases[(i+rep)%3],rep+1);
}
