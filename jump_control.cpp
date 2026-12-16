// Direct replay of all individual steps on small moduli, for comparison only.
#include <gmpxx.h>
#include <iostream>
#include <chrono>
using Z=mpz_class;
static void replay(unsigned n,unsigned k,const char* modulus,const char* seed){
    const Z N(modulus);
    Z x(seed);
    auto start=std::chrono::steady_clock::now();
    unsigned old=0;
    for(unsigned j:{68139921u,136279841u}){
        for(unsigned i=old;i<j;i++){
            x=x*x-2;
            mpz_mod(x.get_mpz_t(),x.get_mpz_t(),N.get_mpz_t());
        }
        auto now=std::chrono::steady_clock::now();
        auto elapsed=std::chrono::duration_cast<std::chrono::nanoseconds>(now-start).count();
        std::cout<<n<<','<<k<<','<<N<<','<<seed<<','<<j<<','<<x<<','<<elapsed<<std::endl;
        old=j;
    }
}
int main(){
    std::cout<<"n,k,modulus,seed,rung,residue,replay_ns\n";
    replay(43,2567805,"22586651642890813439","4785793707797482003");
    replay(73,130293,"1230582592305069367656185855","932720744730653869781803857");
    replay(253,3344889,"1019207083","219810869");
}
