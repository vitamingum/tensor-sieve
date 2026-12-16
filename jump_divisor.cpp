// Work modulo N using exact carry reduction at each trace doubling.
// Build one factor screen so that arbitrary rungs can be read on its divisor.
#include "mixed_ntt.hpp"
#include <numeric>

struct PairStep:Exact {
    std::vector<U> adj;
    std::vector<int32_t> neighbor;
    std::vector<I> carries2;
    explicit PairStep(Params p):Exact(p,true),adj(D),neighbor(D),carries2(jobs){}
    void start(U seed){
        load(Z(static_cast<unsigned long>(seed)));
        neighbor=digits;step();neighbor.swap(digits); // V_1 and V_2
    }
    U product(U x,U y)const{
        W t=W(x)*y;
        U a=t>>64,b=(W(U(t)*inv)*p)>>64;
        return a>=b?a-b:a+p-b;
    }
    void update(bool bit,U seed){
        unsigned chunk=D/jobs;
        parallel(jobs,[&](unsigned t){
            for(unsigned i=t*chunk;i<(t+1)*chunk;++i){
                z[i]=tw[i].mul(p+I(digits[i]),p);
                adj[i]=tw[i].mul(p+I(neighbor[i]),p);
            }
        });
        outside<false>(chunk);z.swap(adj);outside<false>(chunk);z.swap(adj);
        // Finish inside layers on both transforms, with the same read-only tables.
        parallel(jobs,[&](unsigned t){
            for(unsigned i=t*chunk;i<(t+1)*chunk;i+=small)inside<false>(i);
        });
        z.swap(adj);
        parallel(jobs,[&](unsigned t){
            for(unsigned i=t*chunk;i<(t+1)*chunk;i+=small){
                inside<false>(i);
                for(unsigned j=i;j<i+small;++j){
                    U x=adj[j],y=z[j],m=product(x,y);
                    adj[j]=bit?m:square(x);z[j]=bit?square(y):m;
                }
                inside<true>(i);
            }
        });
        outside<true>(chunk);z.swap(adj);
        parallel(jobs,[&](unsigned t){
            for(unsigned i=t*chunk;i<(t+1)*chunk;i+=small)inside<true>(i);
        });
        outside<true>(chunk);
        auto value=[&](unsigned i,U zval){
            U c=bw[i].mul(zval,p);
            if(c>=p)c-=p;
            I v=c>p/2?I(c)-I(p):I(c);
            if(v>I(limit)||v< -I(limit))std::abort();
            return v;
        };
        parallel(jobs,[&](unsigned t){
            I x=t?0:-I(bit?seed:2),y=t?0:-I(bit?2:seed);
            for(unsigned i=t*chunk;i<(t+1)*chunk;++i){
                x=set(i,value(i,z[i])+x);
                int32_t saved=digits[i];
                y=set(i,value(i,adj[i])+y);
                neighbor[i]=digits[i];digits[i]=saved;
            }
            carries[t]=x;carries2[t]=y;
        });
        for(unsigned t=0;t<jobs;++t)propagate((t+1)*chunk,carries[t]);
        digits.swap(neighbor);
        for(unsigned t=0;t<jobs;++t)propagate((t+1)*chunk,carries2[t]);
        digits.swap(neighbor);
    }
};

static Z lcm_odd(unsigned B){
    Z a=1;
    for(unsigned i=3;i<=B;i+=2)mpz_lcm_ui(a.get_mpz_t(),a.get_mpz_t(),i);
    return a;
}
static void trial(Params q,unsigned B,unsigned v,bool control){
    Clock::time_point begin=Clock::now();
    U seed=345946302;
    PairStep t(q);
    Z s=static_cast<unsigned long>(seed),L=lcm_odd(B);
    unsigned bits=mpz_sizeinbase(L.get_mpz_t(),2);
    t.start(seed);
    Z a=s,b=s*s-2;
    auto verify=[&]{
        if(!control)return;
        if(t.residue()!=a)throw std::logic_error("first trace");
        t.digits.swap(t.neighbor);
        if(t.residue()!=b)throw std::logic_error("second trace");
        t.digits.swap(t.neighbor);
    };
    verify();
    for(unsigned i=bits-1;i--;){
        bool bit=mpz_tstbit(L.get_mpz_t(),i);
        t.update(bit,seed);
        if(control){
            Z m=(a*b-s)%t.N;
            if(m<0)m+=t.N;
            if(bit){a=m;b=(b*b-2)%t.N;if(b<0)b+=t.N;}
            else{a=(a*a-2)%t.N;if(a<0)a+=t.N;b=m;}
            verify();
        }
    }
    for(unsigned i=0;i<v;i++){
        t.step();
        if(control){a=(a*a-2)%t.N;if(a<0)a+=t.N;}
    }
    Z x=t.residue();
    if(control&&a!=x)throw std::logic_error("tail");
    auto clock=Clock::now();
    Z g=gcd(t.N,x-2);
    auto stop=Clock::now();
    auto ms=[](auto t){return std::chrono::duration_cast<std::chrono::milliseconds>(t).count();};
    std::cout<<q.n<<','<<B<<','<<v<<','<<bits<<','<<seed<<','<<mpz_get_ui(x.get_mpz_t())
        <<','<<mpz_fdiv_ui(x.get_mpz_t(),1000000007)<<','<<g<<','<<control<<','
        <<ms(clock-begin)<<','<<ms(stop-clock)<<std::endl;
}
int main(int argc,char **argv){
    if(argc!=2)return 2;
    auto cases=parameters(argv[1]);
    std::cout<<"n,B,v,odd_bits,seed,low,mod1e9p7,gcd,reference,trace_ms,gcd_ms\n";
    for(auto p:cases)if(p.n==343||p.n==5893||p.n==35653||p.n==262147)trial(p,128,32,true);
    for(auto p:cases)if(p.n==136279843)trial(p,512,128,false);
}
