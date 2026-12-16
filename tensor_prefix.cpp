// Check every first collision up to a supplied rung by a single product GCD.
#include "mixed_ntt.hpp"
#include <cstdlib>
struct Pair {
    Z a,b; // a + b*sqrt(2)
    Pair mul(const Pair& y)const{return {a*y.a+2*b*y.b,a*y.b+b*y.a};}
};
static Pair start(Pair u){
    Pair x{2,0},y=u;
    for(unsigned k=1;k<9;k++){
        Pair t=u.mul(y);
        t.a-=x.a;t.b-=x.b;
        x=y;y=t;
    }
    return y;
}
static Z reduce(Z t,const Z& N){
    mpz_mod(t.get_mpz_t(),t.get_mpz_t(),N.get_mpz_t());
    return t;
}
// For 0 <= a,b < N, represent a*b as lo + (9*h+r)*2^n.
static Z folded_product(const Z& a,const Z& b,unsigned n,const Z& N){
    Z lo=a*b,h;
    mpz_fdiv_q_2exp(h.get_mpz_t(),lo.get_mpz_t(),n);
    unsigned long r=mpz_fdiv_q_ui(h.get_mpz_t(),h.get_mpz_t(),9);
    mpz_fdiv_r_2exp(lo.get_mpz_t(),lo.get_mpz_t(),n);
    lo+=h+(Z(r)<<n);
    if(lo>=N)lo-=N;
    return lo;
}
static void run(Params p,unsigned d,unsigned steps,bool fold){
    Exact e(p,true);
    const Z N=e.N, A=Z(3)<<((p.n+1)/2);
    const Pair u[]={{9,0},{9+2*long(d),0},{9-2*long(d),0},{9,long(d)},{9,-long(d)}};
    std::vector<Z> v{Z(2)};
    auto t0=Clock::now();
    for(auto z:u){
        Pair x=start(z);
        e.load(reduce(x.a+A*x.b,N));
        for(unsigned j=0;j<steps;j++)e.step();
        v.push_back(e.residue());
    }
    auto t1=Clock::now();
    Z prod=1;
    std::vector<Z> pairs;
    for(unsigned i=1;i<v.size();i++)for(unsigned k=0;k<i;k++){
        Z delta=reduce(v[i]-v[k],N);
        pairs.push_back(delta);
        prod=fold?folded_product(prod,delta,p.n,N):reduce(prod*delta,N);
    }
    Z g=gcd(N,prod);
    auto t2=Clock::now();
    unsigned mask=0;
    if(g>1){
        for(unsigned k=0;k<pairs.size();k++)if(gcd(pairs[k],g)>1)mask|=1u<<k;
    }
    auto ms=[](auto t){return std::chrono::duration_cast<std::chrono::milliseconds>(t).count();};
    std::cout<<p.n<<','<<d<<','<<p.p<<','<<steps;
    for(unsigned i=1;i<v.size();i++)std::cout<<','<<mpz_get_ui(v[i].get_mpz_t());
    std::cout<<','<<mpz_fdiv_ui(prod.get_mpz_t(),1000000007)<<','<<g<<','<<mask<<','
             <<ms(t1-t0)<<','<<ms(t2-t1)<<std::endl;
}
int main(int argc,char**argv){
    if(argc!=2&&argc!=3)return 2;
    bool fold=argc==3&&std::string(argv[2])=="fold";
    if(argc==3&&!fold)return 2;
    std::cout<<"n,d,p,steps,base,plus,minus,root_plus,root_minus,prod_check,gcd,mask,trace_ms,group_ms\n";
    auto cases=parameters(argv[1]);
    for(auto q:cases)if(q.n==343){
        run(q,250,128,fold);
        run(q,250,339,fold);
    }
    for(auto q:cases)if(q.n==136279843)run(q,377,128,fold);
}
