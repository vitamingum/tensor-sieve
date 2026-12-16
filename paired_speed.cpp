// Use the release kernels verbatim. The entry point is local to this benchmark.
#define PAIRED_KERNELS_ONLY
#include "paired_search.cpp"
#undef PAIRED_KERNELS_ONLY
#include <array>
#include <limits>
#include <iomanip>

namespace timing {
enum Method {joint_original, split_original, special, mr3, gmp25,
             joint_fast, split_fast, special_fast, fused_exact, count};
constexpr const char* names[]={"joint","split","llr_proth","mr3","gmp25",
                              "joint_fold","split_fold","llr_proth_fold","llr_proth_crt"};
static_assert(sizeof(U)>=8,"requires 64-bit unsigned long");
volatile U sink=0;

static void domain(U h,U j){
    if(h<3 || h>50000 || !j || j>9000000 || j%6!=3 || Z(j)+2>=(Z(1)<<h))
        throw std::runtime_error("bad benchmark domain");
    U c=j%13;
    for(U i=0;i<h%12;i++)c=2*c%13;
    if(c!=6 && c!=7)throw std::runtime_error("bad residue mod 13");
}

// Given x^2 = (d*q+r)*2^b + lo, substitute d*2^b = -sign mod N.
// Always reduce the square first to keep edge cases x=0 and x=N-1 valid.
template<int sign,int subtract>
static void folded_step(Z& x,const Z& N,U d,U b,Z& y,Z& hi,Z& top){
    y=x*x;
    mpz_fdiv_q_2exp(hi.get_mpz_t(),y.get_mpz_t(),b);
    U r=mpz_tdiv_q_ui(hi.get_mpz_t(),hi.get_mpz_t(),d);
    mpz_fdiv_r_2exp(x.get_mpz_t(),y.get_mpz_t(),b);
    top=r;
    top<<=b;
    x+=top;
    if constexpr(sign==1){
        x-=hi;
        if(x<0)x+=N;
    }else{
        x+=hi;
        if(x>=N)x-=N;
    }
    if constexpr(subtract){
        x-=subtract;
        if(x<0)x+=N;
    }
}

template<int sign,int subtract,bool fast>
static Z ladder(Z x,const Z& n,U d,U b,U steps){
    Z tmp,hi,top;
    for(U i=0;i<steps;i++){
        if constexpr(fast)folded_step<sign,subtract>(x,n,d,b,tmp,hi,top);
        else{
            tmp=x*x;
            if constexpr(subtract)tmp-=subtract;
            mpz_mod(x.get_mpz_t(),tmp.get_mpz_t(),n.get_mpz_t());
        }
    }
    return x;
}

static Z lucas11(U j,const Z& n){
    // V_j(11,1) using the doubling recurrences.
    Z a=11,b=119;
    a%=n;b%=n;
    U t=1;
    while(t<=j/2)t*=2;
    for(U bit=t>>1;bit;bit>>=1){
        Z mid=residue(a*b-11,n);
        if(bit&j){b=residue(b*b-2,n);a=mid;}
        else{a=residue(a*a-2,n);b=mid;}
    }
    return a;
}

template<bool fast>
static unsigned specialized(U h,U j){
    Z t=Z(j)<<h,minus=t-1,plus=t+1;
    const bool left=ladder<-1,2,fast>(lucas11(j,minus),minus,j,h,h-2)==0;
    Z b=13,y;
    if constexpr(fast){
        mpz_powm_ui(y.get_mpz_t(),b.get_mpz_t(),j,plus.get_mpz_t());
        y=ladder<1,0,true>(y,plus,j,h,h-1);
    }else{
        Z exponent=t>>1;
        mpz_powm(y.get_mpz_t(),b.get_mpz_t(),exponent.get_mpz_t(),plus.get_mpz_t());
    }
    return unsigned(left) | (unsigned(y==t)<<1);
}

static unsigned fast_joint(U h,U j){
    Z t=Z(j)<<h,c=t*t-1;
    Z y=ladder<-1,2,true>(start(j,c),c,j*j,2*h,h-2),g;
    mpz_gcd(g.get_mpz_t(),y.get_mpz_t(),c.get_mpz_t());
    if(g==1)return 0;
    if(g==t-1)return 1;
    if(g==t+1)return 2;
    if(g==c)return 3;
    throw std::runtime_error("unexpected gcd");
}

static unsigned fast_split(U h,U j){
    Z t=Z(j)<<h,minus=t-1,plus=t+1;
    bool a=ladder<-1,2,true>(start(j,minus),minus,j,h,h-2)==0;
    bool b=ladder<1,2,true>(start(j,plus),plus,j,h,h-2)==0;
    return unsigned(a)|(unsigned(b)<<1);
}

static bool mr(const Z& n){
    Z d=n-1,a=3,x,tmp;
    U s=mpz_scan1(d.get_mpz_t(),0);
    d>>=s;
    mpz_powm(x.get_mpz_t(),a.get_mpz_t(),d.get_mpz_t(),n.get_mpz_t());
    if(x==1 || x==n-1)return true;
    for(U i=1;i<s;i++){
        tmp=x*x;
        mpz_mod(x.get_mpz_t(),tmp.get_mpz_t(),n.get_mpz_t());
        if(x==n-1)return true;
        if(x==1)return false;
    }
    return false;
}

}
#include "paired_crt.hpp"
namespace timing {
[[gnu::noinline]] static unsigned both(Method m,U h,U j){
    switch(m){
        case joint_original:return joint(h,j);
        case split_original:return split(h,j);
        case special:return specialized<false>(h,j);
        case joint_fast:return fast_joint(h,j);
        case split_fast:return fast_split(h,j);
        case special_fast:return specialized<true>(h,j);
        case fused_exact:return exact_crt(h,j);
        case mr3:case gmp25:{
            Z t=Z(j)<<h,a=t-1,b=t+1;
            if(m==mr3){
                bool l=mr(a),r=mr(b);
                return unsigned(l)|(unsigned(r)<<1);
            }
            int l=mpz_probab_prime_p(a.get_mpz_t(),25),r=mpz_probab_prime_p(b.get_mpz_t(),25);
            return unsigned(l>0)|(unsigned(r>0)<<1);
        }
        default:throw std::runtime_error("unknown test");
    }
}

template<int sign,int subtract>
static void check_steps(U b,U d){
    Z n=(Z(d)<<b)+sign,tmp,hi,top;
    std::array<Z,7> tests={0,1,2,n/2,n-2,n-1,(Z(5)*n)/7};
    for(Z x:tests){
        Z want=residue(x*x-subtract,n);
        folded_step<sign,subtract>(x,n,d,b,tmp,hi,top);
        if(x!=want)throw std::runtime_error("fold mismatch");
    }
}

static void self_check(){
    for(U b:{8,63,64,65,128,129,255,256,4096})for(U d:{1,3,9,33,31137,8999997}){
        check_steps<1,0>(b,d);check_steps<1,2>(b,d);check_steps<-1,2>(b,d);
        check_steps<-1,2>(2*b,d*d);
    }
    for(U h=5;h<=12;h++)for(U j=3;j+2<(1UL<<h);j+=6){
        U t=j<<h;
        if(t%13!=6 && t%13!=7)continue;
        unsigned reference=0;
        for(U side=0;side<2;side++){
            U n=t-1+2*side;
            bool isprime=true;
            for(U f=3;f<=n/f;f+=2)if(n%f==0){isprime=false;break;}
            if(isprime)reference|=1U<<side;
        }
        for(U m:{unsigned(joint_original),unsigned(split_original),unsigned(special),
                 unsigned(joint_fast),unsigned(split_fast),unsigned(special_fast),unsigned(fused_exact)})
            if(both(Method(m),h,j)!=reference)throw std::runtime_error("incorrect verdict");
    }
}

static void bench(U h,U j,int truth,U index,U repeats,U batch){
    domain(h,j);
    if(!batch || batch>10000 || !repeats || repeats>32)throw std::runtime_error("batch bounds");
    for(U round=0;round<repeats;round++){
        std::array<double,count> ns{};
        std::array<unsigned,count> answers{};
        U first=(index+round*4)%count;
        for(U k=0;k<count;k++){
            Method m=Method((first+k)%count);
            U sum=0;
            auto begin=Clock::now();
            for(U i=0;i<batch;i++)sum+=both(m,h,j);
            auto end=Clock::now();
            sink^=sum;
            if(sum%batch)throw std::runtime_error("inconsistent returns");
            answers[m]=sum/batch;
            ns[m]=std::chrono::duration<double,std::nano>(end-begin).count()/batch;
        }
        if(truth<0)truth=answers[special];
        for(int m=0;m<count;m++){
            if(m==mr3 || m==gmp25){
                if((answers[m]&unsigned(truth))!=unsigned(truth))throw std::runtime_error("screen rejected a prime");
            }else if(answers[m]!=unsigned(truth))throw std::runtime_error("inconsistent proof");
        }
        std::cout<<h<<','<<j<<','<<truth<<','<<round+1<<','<<batch<<','<<first<<','
                 <<answers[mr3]<<','<<answers[gmp25];
        for(double x:ns)std::cout<<','<<x;
        std::cout<<'\n';
    }
}
}
#include "paired_width.hpp"
#include "paired_repeat.hpp"

int main(int argc,char** argv){
    try{
        using namespace timing;
        self_check();
        if(argc>1 && std::string(argv[1])=="balanced"){width::balanced();return 0;}
        if(argc>1 && std::string(argv[1])=="record"){width::measure();return 0;}
        if(argc>1 && std::string(argv[1])=="check"){std::cout<<"ok\n";return 0;}
        std::cout<<std::setprecision(14)<<"h,j,truth,round,batch,first,mr3_mask,gmp25_mask";
        for(auto name:names)std::cout<<','<<name<<"_ns";
        std::cout<<'\n';
        for(int m=0;m<count;m++)sink^=both(Method(m),63,9);
        U h,j,runs,repeats,index=0;
        int truth;
        while(std::cin>>h>>j>>truth>>repeats>>runs)bench(h,j,truth,index++,repeats,runs);
        if(!std::cin.eof())throw std::runtime_error("input format");
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
    return 0;
}
