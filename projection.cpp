// Exact end-around carry comparison and a self-contained witness verifier.
// For one successful case we save the actual witness, never a truncated residue.
#include <gmpxx.h>
#include <chrono>
#include <iostream>
#include <string>
#include <stdexcept>

using Z=mpz_class;
using Clock=std::chrono::steady_clock;

static bool prime(unsigned n){
    if(n<2) return false;
    for(unsigned i=2;i<=n/i;i++) if(n%i==0) return false;
    return true;
}

static Z descend(unsigned n,Z x,unsigned steps) {
    Z N=(Z(1)<<n)-1,hi,t;
    for(unsigned i=0;i<steps;i++) {
        t=x*x;
        mpz_fdiv_r_2exp(x.get_mpz_t(),t.get_mpz_t(),n);
        mpz_fdiv_q_2exp(hi.get_mpz_t(),t.get_mpz_t(),n);
        x+=hi;
        x-=2;
        if(x<0) x+=N;
        else if(x>=N) x-=N;
    }
    return x;
}

static bool verify(unsigned n,Z a) {
    if (n<13 || n>1000000 || !prime(n)) throw std::invalid_argument("prime n required in range");
    Z N=(Z(1)<<n)-1;
    if (a<0 || a>=N) throw std::invalid_argument("noncanonical residue");
    // Independent implementation. Use a general remainder here.
    for (unsigned i=0;i<n/4-1;i++) {
        a=(a*a-2)%N;
        if (a<0) a+=N;
    }
    return a==0;
}

static void trial(unsigned n,unsigned seed) {
    unsigned s=n/4-1,steps=n-2-s;
    auto start=Clock::now();
    Z a=descend(n,seed,steps);
    auto split=Clock::now();
    bool passed=descend(n,a,s)==0;
    auto stop=Clock::now();
    if(passed && !verify(n,a)) throw std::logic_error("certificate disagreement");
    using NS=std::chrono::nanoseconds;
    std::cout<<n<<','<<seed<<','<<steps<<','<<s<<','<<passed<<','
             <<std::chrono::duration_cast<NS>(split-start).count()<<','
             <<std::chrono::duration_cast<NS>(stop-split).count()<<','
             <<(passed?a.get_str(16):"")<<'\n'<<std::flush;
}

int main(int argc,char **argv) {
    if (argc==2 && std::string(argv[1])=="--verify") {
        unsigned n;
        std::string a;
        unsigned total=0;
        while(std::cin>>n) {
            if(!(std::cin>>a)) return 1;
            try {
                if(!verify(n,Z(a,16))) return 1;
            } catch (const std::invalid_argument&) {return 1;}
            std::cout<<"Verified zero at n="<<n<<'\n';
            total++;
        }
        return (!std::cin.eof() || !total)?1:0;
    }
    if (argc!=1) return 1;
    std::cout<<"n,seed,producer_steps,verifier_steps,pass,producer_ns,verifier_ns,hex_witness\n";
    for (auto n:{127u,521u,1279u,2203u,2281u,3217u,4253u,4423u,9689u,9941u,
                  11213u,19937u,19949u,44497u,44501u,86243u,86249u}){
        if(!prime(n)) throw std::logic_error("bad fixture");
        trial(n,10);
        trial(n,4);
    }
}
