// Specialized Montgomery squaring of t=1+K*B^m in m+1 limbs, B=2^64.
// Exact GMP comparison. No network, no external assignments.
#include "proth_kernel.hpp"
static long long ns(Clock::time_point start) {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start).count();
}
// Ordinary residues, one single-limb division of the high part per square.
static Z simple(unsigned n,unsigned long k,const Z& t,Z a,unsigned steps){
    Z sq,hi;
    for(unsigned i=0;i<steps;++i){
        sq=a*a;
        mpz_fdiv_q_2exp(hi.get_mpz_t(),sq.get_mpz_t(),n);
        Limb rem=mpz_fdiv_q_ui(hi.get_mpz_t(),hi.get_mpz_t(),k);
        mpz_fdiv_r_2exp(a.get_mpz_t(),sq.get_mpz_t(),n);
        a+=Z(rem)<<n;
        a-=hi;
        if(a<0) a+=t;
    }
    return a;
}
static void check(){
    gmp_randclass rng(gmp_randinit_mt);
    rng.seed(91753UL);
    unsigned cases=0;
    for(unsigned n:{64,65,96,127,128,162,192,256,512,546,1024,2048,8192}){
        unsigned long maxk=(~0UL)>>(n%64);
        for(unsigned long k: {1UL, std::min(43UL,maxk), std::min(6291457UL,maxk),maxk}){
            Z t=(Z(k)<<n)+1;
            for(unsigned i=0;i<20;i++){
                Z a=rng.get_z_range(t);
                if(i<4) a=i;
                if(i>=4&&i<8) a=t-(i-3);
                unsigned steps=i%7;
                Z ref=power(a,Z(1)<<steps,t);
                if(fast(n,k,t,a,steps)!=ref || simple(n,k,t,a,steps)!=ref)
                    throw std::logic_error("exact check failed");
                ++cases;
            }
        }
    }
    std::cerr<<"Verified "<<cases<<" reduction controls\n";
}
static void compare(unsigned n,unsigned long k,unsigned steps,unsigned reps){
    Z ref;
    for(unsigned rep=0;rep<reps;rep++){
        std::array<long long,3> times{};
        for(unsigned i=0;i<3;i++){
            unsigned method=(rep+i)%3;
            auto start=Clock::now();
            Z t=(Z(k)<<n)+1;
            Z v;
            if(method==0) v=power(3,Z(k)<<steps,t);
            else if(method==1) v=fast(n,k,t,power(3,k,t),steps);
            else v=simple(n,k,t,power(3,k,t),steps);
            times[method]=ns(start);
            if(!i&&!rep) ref=v;
            if(v!=ref || v<0 || v>=t) throw std::runtime_error("divergent residue");
        }
        std::cout<<n<<','<<k<<','<<steps<<','<<rep<<','<<times[0]<<','<<times[1]<<','<<times[2]
                 <<','<<ref.get_ui()<<','<<(steps==n-1?(ref==(Z(k)<<n)?1:0):-1)<<'\n'<<std::flush;
    }
}
int main(int argc,char** argv){
    check();
    std::cout<<"n,k,steps,rep,powm_ns,redc_ns,fold_ns,low64,prime\n";
    if(argc==2&&std::string(argv[1])=="--scale"){
        // The first record-length candidate has the known divisor 1451.
        // Dense starting value for a bounded, reproducible arithmetic benchmark.
        const unsigned n=136279842;
        const unsigned long k=7;
        Z t=(Z(k)<<n)+1;
        if(t%1451!=0) throw std::logic_error("factor");
        gmp_randclass rng(gmp_randinit_mt);
        rng.seed(1793UL);
        Z a=rng.get_z_range(t);
        Z ref;
        for(unsigned rep=0;rep<3;rep++){
            long long times[3]{};
            for(unsigned i=0;i<3;i++){
                unsigned method=(rep+i)%3;
                auto start=Clock::now();
                Z v=method==0 ? power(a,16,t) : method==1 ? fast(n,k,t,a,4) : simple(n,k,t,a,4);
                times[method]=ns(start);
                if(!i&&!rep) ref=v;
                if(v!=ref||v%1451!=power(a,16,1451)) throw std::runtime_error("scale mismatch");
            }
            std::cout<<n<<','<<k<<",4,"<<rep<<','<<times[0]<<','<<times[1]<<','<<times[2]<<','<<ref.get_ui()<<",-1\n"<<std::flush;
        }
        return 0;
    }
    if(argc!=1) throw std::invalid_argument("usage: proth_redc [--scale]");
    for(auto [n,k]:std::vector<std::pair<unsigned,unsigned long>>{
        {128,295},{192,133},{256,553},{512,223},{1024,43},{2048,43},
        {4096,43},{4130,6291457},{8192,43},{8226,6291457},{16384,43},{16418,6291457}})
        compare(n,k,n-1,6);
}
