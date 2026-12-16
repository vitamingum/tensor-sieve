// Compare exact two-step blocks with two ordinary NTT rounds on identical inputs.
#include "fused_pair.hpp"
#include <iomanip>

static Z seed(unsigned n){
    if(n%30==13)return 345946302;
    if(n==23647||n==35647)return 2186871698UL;
    if(n==83415)return 1330670;
    throw std::invalid_argument("missing Lucas seed");
}
static void timings(Params p,Params q,const std::string& mode){
    const unsigned n=p.n;
    const bool full=mode=="full",from_seed=mode=="seed",record=p.l==23;
    const unsigned steps=full?n-2:from_seed?128:record?4:8;
    const unsigned reps=from_seed?1:record?6:full?1:3;
    gmp_randclass rng(gmp_randinit_mt);rng.seed(217012+n);
    for(unsigned r=0;r<reps;r++){
        Z start;
        if(from_seed||full)start=seed(n);
        else start=rng.get_z_range((Z(9)<<n)-1);
        const unsigned warm=from_seed?18:0;
        auto launch=[&](Layout& t){
            if(!warm){t.load(start);return;}
            Reference e(n);e.x=start;
            for(unsigned i=0;i<warm;++i)e.step();
            t.load(e.x);
        };
        Z out,ordinary;
        Pair::Stats s;
        long long fused=0,base=0,total=0,base_total=0,setup=0,load=0,extract=0;
        for(unsigned i=0;i<2;++i){
            if((r+i)%2==0){
                total=ns([&]{
                    std::unique_ptr<Pair> t;
                    setup=ns([&]{t=std::make_unique<Pair>(p,q,true);});
                    load=ns([&]{launch(t->a);});
                    fused=ns([&]{
                        for(unsigned k=warm;k+1<steps;k+=2)t->step(s,record);
                        if((steps-warm)%2)t->a.step();
                    });
                    extract=ns([&]{out=t->a.residue();});
                });
            }else{
                base_total=ns([&]{
                    Exact e(p,true);
                    launch(e);
                    base=ns([&]{for(unsigned k=warm;k<steps;++k)e.step();});
                    ordinary=e.residue();
                });
            }
        }
        if(out!=ordinary)throw std::logic_error("ordinary NTT mismatch");
        if(!from_seed){
            Reference e(n);
            e.x=start;
            for(unsigned i=0;i<steps;++i)e.step();
            if(e.x!=out)throw std::logic_error("GMP mismatch");
        }else{
            // The harness checks the complete GMP output digest from round 12.
            if(!mpz_out_raw(stdout,out.get_mpz_t()))throw std::runtime_error("write failed");
        }
        auto& log=from_seed?std::cerr:std::cout;
        log<<mode<<','<<n<<','<<r<<','<<steps<<','<<warm<<','<<s.fused<<','<<s.fallback<<','
           <<std::setprecision(12)<<s.peak<<','<<s.guard<<','<<s.work<<','<<s.carry<<','
           <<fused<<','<<base<<','<<setup<<','<<load<<','<<extract<<','<<total<<','<<base_total
           <<','<<mpz_get_ui(out.get_mpz_t())<<','<<(out==0)<<",match"<<std::endl;
    }
}
static void stress(Params p,Params q){
    Pair t(p,q,true);
    Reference e(p.n);
    gmp_randclass rng(gmp_randinit_mt);rng.seed(934+p.n);
    for(unsigned r=0;r<8;++r){
        e.x=rng.get_z_range(e.N);
        if(r==4)e.x=0;
        if(r==5)e.x=e.N-1;
        t.a.load(e.x);
        if(r<4){
            for(unsigned i=0;i<t.a.D;++i){
                int h=(t.a.extra(i)?3:1)<<(t.a.width[i]-1);
                bool neg=(r==0)||(r==2&&i%2)||(r==3&&i%17<8);
                t.a.digits[i]=neg?-h:h-1;
            }
            e.x=t.a.residue();
        }
        Pair::Stats s;
        std::vector<int32_t> original=t.a.digits;
        t.step(s,p.l==23);
        e.step();e.step();
        if(t.a.residue()!=e.x)throw std::logic_error("fallback or CRT failure");
        const char* unsafe="unneeded";
        if(s.fallback){
            // Deliberate negative control only. Never used to make a primality decision.
            t.a.digits=original;t.lane(t.a,t.f);t.lane(t.b,t.g);t.finish();
            unsafe=t.a.residue()==e.x?"same":"wrong";
        }
        std::cout<<p.n<<','<<r<<','<<s.fused<<','<<s.fallback<<','<<std::setprecision(12)
                 <<s.peak<<','<<unsafe<<",match"<<std::endl;
    }
}
int main(int argc,char**argv){
    if(argc!=3)throw std::invalid_argument("fields.csv seed|record|dense|full|stress");
    const std::string mode=argv[2];
    auto data=parameters(argv[1]);
    if(data.size()%2)throw std::invalid_argument("missing pair");
    if(mode=="stress")std::cout<<"n,case,fused,fallback,ratio,unchecked,status\n";
    else (mode=="seed"?std::cerr:std::cout)
        <<"mode,n,rep,steps,warm,fused,fallback,ratio,guard_ns,lanes_ns,carry_ns,block_ns,base_ns,"
          "setup_ns,load_ns,extract_ns,total_ns,base_total_ns,low64,zero,status\n";
    for(unsigned i=0;i<data.size();i+=2){
        Params p=data[i],q=data[i+1];
        if(mode=="stress")stress(p,q);
        if((mode=="record"||mode=="seed")&&p.l==23)timings(p,q,mode);
        if(mode=="full"&&p.n<=83415)timings(p,q,mode);
        if(mode=="dense"&&p.n>83415&&p.l<23)timings(p,q,mode);
    }
}
