#include "cut_fourth.hpp"

static Z start(unsigned n){
    if(n%30==13)return 345946302;
    if(n==23647||n==35647)return Z(2186871698UL);
    if(n==83415)return 1330670;
    throw std::invalid_argument("missing seed");
}
static void probe(Params p,Params q,unsigned reps,bool terminal){
    Exact e(p,true);
    std::unique_ptr<Gate4> g;
    long long setup=ns([&]{g=std::make_unique<Gate4>(e,p,q);});
    Reference r(p.n);
    gmp_randclass rng(gmp_randinit_mt);rng.seed(45489+p.n);
    for(unsigned rep=0;rep<reps;++rep){
        if(terminal){
            r.x=start(p.n);
            for(unsigned i=0;i<p.n-5;++i)r.step();
        }else r.x=rng.get_z_range(e.N);
        Z initial=r.x;
        e.load(initial);
        Z root=Z(3)<<((e.n+1)/2);
        Gate4::Result gate{};
        long long direct=0,gate_ns=0,extra=0;
        bool accept=false,second=false;
        Z y;
        for(unsigned i=0;i<2;++i){
            if((rep+i)%2==0){
                gate_ns=ns([&]{gate=g->test();});
                if(gate.pass){
                    extra=ns([&]{
                        g->reuse_square();
                        second=(e.n>=16*e.D?mixed_cut(e,true):radix_cut(e.residue(),p.n,true)).possible();
                        if(second){
                            e.step();
                            Z check=e.residue();
                            accept=check==root||check==e.N-root;
                        }
                    });
                    if(i==0)e.load(initial);
                }
            }
            else{
                direct=ns([&]{e.step();e.step();});
                y=e.residue();
                if(i==0)e.load(initial);
            }
        }
        r.step();r.step();
        if(r.x!=y)throw std::logic_error("direct mismatch");
        bool hit=(y==root||y==e.N-root);
        r.step();
        if(hit!=(r.x==0)||hit!=accept)throw std::logic_error("bad gate");
        if(p.l<=8){
            // Compare the actual rational carry against a small exact tensor.
            e.load(initial);
            std::vector<Z> a;
            for(auto d:e.digits)a.emplace_back(d);
            auto basis=[&](unsigned i)->Z{
                return Z(i==0?1:i<=e.half?3:9)<<e.offset(i);
            };
            for(int k=0;k<2;++k){
                std::vector<Z> c(e.D);
                for(unsigned i=0;i<e.D;++i)for(unsigned j=0;j<e.D;++j){
                    unsigned h=(i+j)%e.D;
                    Z b=basis(h);
                    if(i+j>=e.D)b*=e.N+1;
                    c[h]+=a[i]*a[j]*(basis(i)*basis(j)/b);
                }
                c[0]-=2;a=c;
            }
            Z z=0;
            for(unsigned i=0;i<e.D;++i)z+=a[i]*basis(i);
            Z Q=as_mp(g->P),inv;
            mpz_invert(inv.get_mpz_t(),e.N.get_mpz_t(),Q.get_mpz_t());
            Z d=Q;
            for(int sign:{-1,1}){
                Z b=(z+sign*root)*inv%Q;
                if(b<0)b+=Q;
                if(b>Q/2)b=Q-b;
                d=std::min(d,b);
            }
            if(d!=gate.distance)throw std::logic_error("scalar contraction mismatch");
        }
        std::cout<<p.n<<','<<rep<<','<<terminal<<','<<setup<<','<<gate.estimate<<','<<gate.transforms
                 <<','<<gate_ns<<','<<direct<<','<<gate.bound<<','<<gate.distance<<','<<gate.pass<<','
                 <<hit<<','<<extra<<','<<second<<",match"<<std::endl;
    }
}
int main(int argc,char**argv){
    if(argc!=2)throw std::invalid_argument("weight_pair_fields.csv");
    auto data=parameters(argv[1]);
    std::cout<<"n,rep,terminal,setup_ns,estimate_ns,project_ns,gate_ns,two_steps_ns,limit,distance,pass,hit,extra_ns,second_pass,status\n";
    for(unsigned i=0;i<data.size();i+=2){
        Params a=data.at(i),b=data.at(i+1);
        if(a.n<=83415)probe(a,b,1,true);
        if(a.l<=8||a.l==23)probe(a,b,a.l==23?12:8,false);
    }
}
