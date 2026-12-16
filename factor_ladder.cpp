// Full scalar walk in the field of a certified factor only.
// No exponent reduction in this replay. Uses direct affine-line Kummer formulas.
#include <gmpxx.h>
#include <chrono>
#include <iostream>
#include <cstdint>
#include <stdexcept>
using U=uint64_t;
using W=__uint128_t;
using Clock=std::chrono::steady_clock;
constexpr U q=247274277961729ULL;
constexpr U base=6469693230ULL;
constexpr U inv=1-(q-1)+(q-1)*(q-1);
static_assert(q*inv==1);
static inline U add(U a,U b){U v=a+b;return v>=q?v-q:v;}
static inline U sub(U a,U b){return a>=b?a-b:q-b+a;}
static inline U mul(U a,U b){
    W t=W(a)*b;
    U hi=t>>64,lo=(W(U(t)*inv)*q)>>64;
    return sub(hi,lo);
}
static inline U sq(U a){return mul(a,a);}
static U mont(U t){return (W(t)<<64)%q;}
struct L{U x,z;};
static U coord(L p){
    if(!p.z)throw std::runtime_error("infinite or degenerate point");
    U v=mont(1),b=p.z;
    for(U k=q-2;k;k>>=1){
        if(k&1)v=mul(v,b);
        b=sq(b);
    }
    return mul(mul(p.x,v),1);
}
template<int s> static L walk(const mpz_class& k,L D){
    L A{mont(1),0}, B=D;
    for(long j=mpz_sizeinbase(k.get_mpz_t(),2)-1;j>=0;j--){
        bool bit=mpz_tstbit(k.get_mpz_t(),j);
        if(bit)std::swap(A,B);
        U x=A.x,z=A.z,u=B.x,v=B.z;
        U a=sq(x),b=sq(z),t=mul(x,z);
        U h=mul(x,u),r=mul(z,v);
        B={mul(D.z,sq(s>0?sub(h,r):add(h,r))),mul(D.x,sq(sub(mul(x,v),mul(z,u))))};
        t=add(t,t);
        A={sq(s>0?sub(a,b):add(a,b)),mul(add(t,t),s>0?add(a,b):sub(a,b))};
        if(bit)std::swap(A,B);
    }
    return A;
}
template<int s> static void run(const mpz_class& k,U a){
    auto t=Clock::now();
    L B=walk<s>(k,L{mont(a),mont(1)});
    L end=walk<s>(mpz_class((unsigned long)base),B);
    auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-t).count();
    std::cout<<s<<','<<a<<','<<mpz_sizeinbase(k.get_mpz_t(),2)<<','<<coord(B)<<','<<coord(end)<<','<<ns<<std::endl;
}
int main(){
    mpz_class k;
    mpz_ui_pow_ui(k.get_mpz_t(),base,(1<<21)-1);
    std::cout<<"sign,seed,scalar_bits,intermediate,endpoint,walk_ns\n";
    run<1>(k,82);
    run<-1>(k,82);
    run<1>(k,67);
}
