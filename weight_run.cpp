// Exact full Lucas traces, high-width probes and complete-residue cross-checks.
#include "mixed_ntt.hpp"

static Z seed(int n){
    if(n%30==13)return Z(345946302);
    if(n==23647||n==35647)return Z(2186871698UL);
    if(n==83415)return Z(1330670);
    throw std::invalid_argument("need a known seed");
}
static unsigned jobs(unsigned D){
    if(D<2048)return 1;
    if(D<=4096)return 4;
    if(D<65536)return 8;
    return D>=(1<<21)?128:32;
}
static void configure(Exact& t,unsigned j){
    if(!j||j>t.D/4 || (j&(j-1)))throw std::invalid_argument("work division");
    t.jobs=j;
    t.carries.resize(j);
    t.small=std::min(65536u,t.D/t.jobs);
}
static void checks(Params q,bool stress=false){
    Exact t(q,true);
    Reference f(q.n);
    gmp_randclass rng(gmp_randinit_mt);rng.seed(15273+q.n);
    int tests=0;
    for(unsigned j=stress?12:0;j<16;++j){
        configure(t,(j&1)?jobs(t.D):1);
        f.x=rng.get_z_range(f.N);
        if(j<3)f.x=j;
        if(j>=3 && j<6)f.x=f.N-(j-2);
        if(j==6)f.x=(f.N-1)/2;
        if(j==7)f.x=(f.N+1)/2;
        t.load(f.x);
        if(t.residue()!=f.x)throw std::runtime_error("load roundtrip");
        if(j>=12){
            // Maximal signed digits, including both factors of 3.
            for(unsigned i=0;i<t.D;++i){
                int m=(t.extra(i)?3:1)<<(t.width[i]-1);
                bool neg=(j==12)||(j==14 && i%2)||(j==15 && (i/4)%2);
                t.digits[i]=neg?-m:m-1;
            }
            f.x=t.residue();
        }
        for(int r=0;r<(stress?1:4);r++){
            f.step();t.step();
            if(f.x!=t.residue())throw std::runtime_error("wrong coefficient, carry or reduction");
            ++tests;
        }
    }
    std::cout<<q.n<<','<<q.l<<','<<tests<<",pass"<<std::endl;
}
struct Row{
    long long setup=0,load=0,steps=0,extract=0,whole=0;
    unsigned workers=1;
    Z result;
};
static Row run(Params q,int mode,unsigned count,const Z& start,unsigned warm){
    Row out;
    out.whole=ns([&]{
        if(!mode){
            Reference r(q.n);r.x=start;
            out.steps=ns([&]{for(unsigned i=0;i<count;++i)r.step();});
            out.result=std::move(r.x);
        }else{
            std::unique_ptr<Exact> e;
            out.setup=ns([&]{
                e=std::make_unique<Exact>(q,mode==2);
                out.workers=mode==2?jobs(e->D):1;
                configure(*e,out.workers);
            });
            // For the hybrid test, charge the growing GMP prefix to the load time.
            out.load=ns([&]{
                if(warm){
                    Reference early(q.n);
                    early.x=start;
                    for(unsigned i=0;i<warm;++i)early.step();
                    e->load(early.x);
                }else e->load(start);
            });
            out.steps=ns([&]{for(unsigned i=warm;i<count;++i)e->step();});
            out.extract=ns([&]{out.result=e->residue();});
        }
    });
    return out;
}
static void benchmark(Params q,const std::string& kind,unsigned reps){
    gmp_randclass rng(gmp_randinit_mt);rng.seed(217012+q.n);
    const bool short_run=kind=="prefix"||kind=="hybrid";
    const unsigned count=kind=="full"?q.n-2:kind=="hybrid"?128:kind=="prefix"?64:q.l>=20?4:q.l>=18?16:64;
    const unsigned methods=short_run||jobs(1u<<q.l)==1?2:3;
    for(unsigned rep=0;rep<reps;++rep){
        const Z N=(Z(9)<<q.n)-1;
        Z start=kind=="dense"?Z(rng.get_z_range(N)):seed(q.n);
        std::array<Row,3> rows;
        for(unsigned i=0;i<methods;++i){
            unsigned mode=(rep+i)%methods;
            if(mode==1&&short_run)mode=2;
            rows[mode]=run(q,mode,count,start,kind=="hybrid"?18:0);
        }
        for(unsigned m=0;m<3;++m)if(rows[m].whole){
            auto &r=rows[m];
            if(r.result!=rows[0].result)throw std::logic_error("full residue mismatch");
            std::cout<<kind<<','<<q.n<<','<<q.l<<','<<count<<','<<rep<<','<<m<<','<<r.workers<<','
                     <<r.setup<<','<<r.load<<','<<r.steps<<','<<r.extract<<','<<r.whole<<','
                     <<mpz_get_ui(r.result.get_mpz_t())<<','<<(r.result==0)<<",match"<<std::endl;
        }
    }
}
int main(int argc,char**argv){
    // Emit a canonical GMP binary integer for comparing independently timed processes.
    if(argc==2&&std::string(argv[1])=="--gmp128"){
        Params q{136279843,23,0,0,0,0};
        Row r=run(q,0,128,seed(q.n),0);
        return mpz_out_raw(stdout,r.result.get_mpz_t())?0:1;
    }
    if(argc!=3)throw std::invalid_argument("weight_fields.csv check|stress|full|dense|record|prefix|hybrid|--exact128");
    std::string mode=argv[2];
    if(mode=="--exact128"){
        auto cases=parameters(argv[1]);
        if(cases.size()!=1||cases[0].n!=136279843||cases[0].l!=23)
            throw std::invalid_argument("need record field");
        Row r=run(cases[0],2,128,seed(cases[0].n),18);
        return mpz_out_raw(stdout,r.result.get_mpz_t())?0:1;
    }
    if(mode=="check"||mode=="stress")std::cout<<"n,logd,tests,status\n";
    else std::cout<<"kind,n,logd,steps,rep,method,jobs,setup_ns,load_ns,steps_ns,extract_ns,total_ns,low64,zero,status\n";
    for(auto q:parameters(argv[1])){
        if(mode=="check"&&q.l<=18)checks(q);
        if(mode=="stress"&&q.l==23)checks(q,true);
        if(mode=="full"&&q.n<=83415)benchmark(q,mode,3);
        if(mode=="dense"&&q.n>83415&&q.l<23)benchmark(q,mode,3);
        if(mode=="record"&&q.l==23)benchmark(q,"dense",6);
        if((mode=="prefix"||mode=="hybrid")&&q.l==23)benchmark(q,mode,1);
    }
}
