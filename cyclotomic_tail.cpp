// Replay a proposed tail. Inputs are predicted targets, never claimed to be observed residues.
#include <gmpxx.h>
#include <chrono>
#include <iostream>
#include <stdexcept>
using Z=mpz_class;
using Clock=std::chrono::steady_clock;
constexpr unsigned D=1u<<22;
static Z monomial(unsigned long a,unsigned s,unsigned e){
    Z z;
    mpz_ui_pow_ui(z.get_mpz_t(),a,e);
    z<<=(s*e);
    return z;
}
static long long elapsed(Clock::time_point start){
    return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start).count();
}
static Z signed_power(unsigned long a,unsigned s,unsigned e){
    Z p=monomial(a,s,e%D);
    return e>=D?-p:p;
}
int main(int argc,char** argv){
    bool lift=argc==2&&std::string(argv[1])=="lift";
    if(argc!=1&&!lift)return 2;
    std::cout<<"a,s,k,t,bits,target_bits,target_check,construct_ns,steps,tail_ns,endpoint\n";
    for(unsigned a:{181u,46075u,49u}){
        if((a==49)!=lift)continue;
        unsigned s=lift?27:a==181?25:17,k=lift?24:s==25?23:15;
        unsigned t=s==17?4571904:1787331;
        Z N=monomial(a,s,D)+1;
        auto begin=Clock::now();
        Z y;
        if(lift){
            unsigned d=(t-1)/2;
            y=57344*(signed_power(a,s,d+D/4)+signed_power(a,s,(d+2*D-D/4)%(2*D)));
        }else y=signed_power(a,s,t);
        mpz_mod(y.get_mpz_t(),y.get_mpz_t(),N.get_mpz_t());
        auto prepare=elapsed(begin);
        Z x=y;
        begin=Clock::now();
        for(unsigned i=1;i<k;i++){
            x=x*x;
            mpz_mod(x.get_mpz_t(),x.get_mpz_t(),N.get_mpz_t());
            if(lift&&i==1&&x!=monomial(a,s,t))throw std::logic_error("wrong lift");
        }
        auto time=elapsed(begin);
        if(x!=N-1)throw std::logic_error("wrong tail");
        std::cout<<a<<','<<s<<','<<k<<','<<t<<','<<mpz_sizeinbase(N.get_mpz_t(),2)<<','
            <<mpz_sizeinbase(y.get_mpz_t(),2)<<','<<mpz_fdiv_ui(y.get_mpz_t(),1000000007)
            <<','<<prepare<<','<<k-1<<','<<time<<",-1"<<std::endl;
    }
}
