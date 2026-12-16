// Local timed comparison. The accelerated path falls back to ordinary LL when needed.
#include <gmpxx.h>
#include <array>
#include <chrono>
#include <iostream>
#include <stdexcept>
#include <vector>
using Z=mpz_class;
using Clock=std::chrono::steady_clock;

struct Outcome { bool positive; unsigned steps; char path; };

static int first_zero(unsigned p, const Z& N, long start, unsigned last, bool scan) {
    // A signed initial value saves an unnecessary full-width first square.
    Z x=start, hi, t;
    for(unsigned i=1;i<=last;i++) {
        t=x*x;
        mpz_fdiv_q_2exp(hi.get_mpz_t(),t.get_mpz_t(),p);
        mpz_fdiv_r_2exp(x.get_mpz_t(),t.get_mpz_t(),p);
        x+=hi;
        x-=2;
        if(x<0) x+=N;
        if(x>=N) x-=N;
        if(scan && x==0) return int(i);
    }
    return x==0?int(last):-1;
}

static Outcome run(unsigned p, bool use_seed) {
    Z N=(Z(1)<<p)-1;
    unsigned spent=0;
    if(use_seed) {
        long P=p%4==1 ? long(p) : -long(p);
        int J=mpz_si_kronecker(P-1,N.get_mpz_t());
        if(!J) return {false,0,'G'}; // 0<abs(P-1)<N
        if(J==-1) {
            unsigned last=p-3-((p&(p+1))==0);
            int i=first_zero(p,N,4*P-2,last,true);
            if(i<0) return {false,last,'D'};
            if(unsigned(i)+2>p/2) return {true,unsigned(i),'O'};
            spent=i;
        }
    }
    return {first_zero(p,N,4,p-2,false)>=0,spent+p-2,'L'};
}

int main(){
    std::vector<unsigned> primes;
    for(unsigned p=13;p<=4096;p+=2) {
        bool ok=true;
        for(unsigned d=3;d*d<=p;d+=2) if(p%d==0){ok=false;break;}
        if(ok) primes.push_back(p);
    }
    for(unsigned p:{4253,4423,8191,9689,9941,11213,19937,19949}) primes.push_back(p);
    std::cout<<"p,repeat,prime,path,steps,ll_steps,seed_ns,ll_ns\n";
    for(unsigned r=0;r<4;r++) for(unsigned p:primes) {
        std::array<long long,2> times{};
        std::array<Outcome,2> results{};
        for(unsigned i=0;i<2;i++){
            unsigned j=(r+i+p/2)%2;
            auto start=Clock::now();
            results[j]=run(p,j==0);
            times[j]=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start).count();
        }
        auto a=results[0], b=results[1];
        if(a.positive!=b.positive) throw std::logic_error("LL mismatch");
        std::cout<<p<<','<<r<<','<<b.positive<<','<<a.path<<','<<a.steps<<','<<b.steps
                 <<','<<times[0]<<','<<times[1]<<'\n';
    }
}
