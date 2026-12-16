// One-process comparison. Call the same reduced tensor kernel as the CLI,
// without measuring argument parsing, printing, or process creation.
#define main folded_product_command
#include "fold_product.cpp"
#undef main
#include <array>
#include <iomanip>

namespace speed {
enum Verdict { composite=0, probable=1, prime=2, unresolved=3 };
enum Method { tensor, ll_mod, ll_fold, mr3, gmp25, count };
constexpr const char* names[]={"tensor","ll_mod","ll_fold","mr3","gmp25"};
constexpr const char* labels[]={"composite","probable","prime","unresolved"};
volatile U consumed=0;

static Verdict tensor_result(const Z& N,U p){
    Z need=(sqrt(N)-1)/(2*p);
    if(!need.fits_ulong_p())throw std::runtime_error("index limit");
    Z z=power(3,2*p,N);
    if(gcdz(z,N)!=1)throw std::runtime_error("unexpected seed");
    auto result=reduced(z,N,need.get_ui(),p,true,false);
    Z g=gcdz(result.score,N);
    if(g==1)return prime;
    Z factor=g==N?result.factor:g;
    if(factor==0)return unresolved;
    if(factor<=1 || factor>=N || N%factor!=0)throw std::runtime_error("incorrect factor");
    return composite;
}

static Verdict lucas_lehmer(const Z& N,U p,bool carry){
    Z s=4,tmp,hi;
    for(U i=0;i<p-2;i++){
        tmp=s*s;
        if(carry){
            mpz_fdiv_q_2exp(hi.get_mpz_t(),tmp.get_mpz_t(),p);
            mpz_fdiv_r_2exp(s.get_mpz_t(),tmp.get_mpz_t(),p);
            s+=hi;
            s-=2;
            if(s<0)s+=N;
            else if(s>=N)s-=N;
        }else{
            tmp-=2;
            mpz_mod(s.get_mpz_t(),tmp.get_mpz_t(),N.get_mpz_t());
        }
    }
    return s==0?prime:composite;
}

[[gnu::noinline]] static Verdict decide(Method method,U p){
    if(!prime_length(p))throw std::runtime_error("odd prime exponent required");
    Z N=(Z(1)<<p)-1;
    switch(method){
        case tensor:return tensor_result(N,p);
        case ll_mod:return lucas_lehmer(N,p,false);
        case ll_fold:return lucas_lehmer(N,p,true);
        case mr3:{
            // For odd p >= 3, N-1 = 2*d with d odd. There are no
            // subsequent squarings in the strong probable-prime test.
            Z base=3,d=(N-1)/2,r;
            mpz_powm(r.get_mpz_t(),base.get_mpz_t(),d.get_mpz_t(),N.get_mpz_t());
            return (r==1 || r==N-1)?probable:composite;
        }
        case gmp25:{
            int v=mpz_probab_prime_p(N.get_mpz_t(),25);
            return v==2?prime:v==1?probable:composite;
        }
        default:throw std::runtime_error("invalid method");
    }
}

static double batch(Method method,U p,U runs,Verdict& result){
    U accumulator=0;
    auto start=Clock::now();
    for(U i=0;i<runs;i++){
        result=decide(method,p);
        accumulator+=result;
    }
    double elapsed=std::chrono::duration<double,std::nano>(Clock::now()-start).count();
    consumed^=accumulator;
    if(accumulator!=runs*result)throw std::runtime_error("changing verdict");
    return elapsed;
}

static void compare(U p,U repeats){
    std::array<U,count> sizes{};
    Verdict v=unresolved;
    const auto expected=decide(ll_mod,p);
    for(int i=0;i<count;i++){
        const auto method=Method(i);
        U runs=1;
        if(i!=tensor || p<=73){
            // Warm up and calibrate short calls in batches. Long tensor
            // calls are each timed once per round, without a separate run.
            while(batch(method,p,runs,v)<4000000 && runs<131072)runs*=2;
        }
        sizes[i]=runs;
    }
    for(U rep=0;rep<repeats;rep++){
        for(U j=0;j<count;j++){
            Method method=Method((j+rep)%count);
            U runs=sizes[method];
            double ns=batch(method,p,runs,v);
            if((expected==prime && v!=prime && v!=probable) ||
               (expected==composite && v!=composite) ||
               (method<=ll_fold && v!=expected))throw std::runtime_error("disagreement");
            std::cout<<p<<','<<names[method]<<','<<rep+1<<','<<j+1<<','<<runs<<','
                     <<ns<<','<<ns/runs<<','<<labels[v]<<','<<gmp_version<<'\n';
        }
        std::cout.flush();
    }
}
} // namespace speed

int main(int argc,char** argv){
    try{
        if(argc!=2)throw std::runtime_error("use small, large, or smoke");
        std::cout<<std::setprecision(14)<<"p,method,repeat,position,runs,batch_ns,ns_per_call,verdict,gmp\n";
        std::string mode=argv[1];
        if(mode=="smoke"){
            speed::compare(23,1);
            speed::compare(31,1);
        }else if(mode=="small"){
            for(U p:{11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89})
                speed::compare(p,7);
        }else if(mode=="large"){
            speed::compare(107,3);
        }else throw std::runtime_error("invalid choice");
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
    return 0;
}
