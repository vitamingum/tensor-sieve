#include "endpoint.hpp"
#include <numeric>
static Z trace_start(unsigned n){
    if(n%30==13)return 345946302;
    if(n==23647||n==35647)return Z(2186871698UL);
    if(n==83415)return 1330670;
    throw std::invalid_argument("no Lucas seed");
}
static Z target(unsigned n){return Z(3)<<((n+1)/2);}
static bool known(const Z& y,const Z& a,const Z& N){return y==a||y==N-a;}
static void benchmark(Params p){
    Exact e(p,true);
    Z a=target(e.n);
    gmp_randclass rng(gmp_randinit_mt);rng.seed(518+e.n);
    Reference r(e.n);
    std::cout<<"n,rep,mix_ns,radix_ns,full_ns,mix_low,mix_limit,mix_pass,radix_low,radix_limit,radix_pass,hit,status\n";
    for(unsigned i=0;i<18;i++){
        Z x=rng.get_z_range(r.N);
        e.load(x);
        Cut m{},b{};
        r.x=x;r.step();
        long long cm=0,cb=0,cf=0;
        for(unsigned j=0;j<3;++j){
            switch((j+i)%3){
                case 0: cm=ns([&]{m=mixed_cut(e,true);});break;
                case 1: cb=ns([&]{b=radix_cut(x,e.n,true);});break;
                case 2:
                    cf=ns([&]{e.step();});
                    // Rotate the order. A subsequent mixed check needs the original state.
                    if(j<2){
                        if(r.x!=e.residue())throw std::logic_error("reference");
                        e.load(x);
                    }
                    break;
            }
        }
        if(i%3==0&&r.x!=e.residue())throw std::logic_error("full");
        bool hit=known(r.x,a,r.N);
        if(hit&&(!m.possible()||!b.possible()))throw std::logic_error("rejected root");
        std::cout<<e.n<<','<<i<<','<<cm<<','<<cb<<','<<cf<<','<<m.residue<<','<<m.bound<<','
                 <<m.possible()<<','<<b.residue<<','<<b.bound<<','<<b.possible()<<','<<hit<<",match"<<std::endl;
    }
}
static void stress(Params p){
    const unsigned n=p.n;
    Z a=target(n);
    Reference r(n);
    Exact e(p,true);
    gmp_randclass rng(gmp_randinit_mt);rng.seed(n+35461);
    unsigned mix=0,rad=0,neg=0;
    for(unsigned j=0;j<40;j++){
        Z x=rng.get_z_range(e.N);
        if(j<4)x=j;
        if(j>=4&&j<8)x=e.N-(j-3);
        if(j==8)x=a;if(j==9)x=e.N-a;
        if(j<14&&j>=10)x=(e.N>>1)+int(j)-12;
        e.load(x);
        if(j>=14&&j<18){
            for(unsigned i=0;i<e.D;i++){
                int lim=(e.extra(i)?3:1)<<(e.width[i]-1);
                bool neg=j==14||(j==16&&i%2)||(j==17&&i%5==1);
                e.digits[i]=neg?-lim:lim-1;
            }
            x=e.residue();
        }
        auto m=mixed_cut(e,true),b=radix_cut(x,n,true);
        e.step();
        Z y=e.residue();
        r.x=x;r.step();
        if(r.x!=y)throw std::logic_error("step mismatch");
        // Independent check. A measured carry must remain bounded after subtracting y-0.
        // The raw signed digits can differ from canonical y, but the represented residue is y.
        Cut shifted{m.residue+mpz_get_ui(y.get_mpz_t()),m.bound+2};
        Cut shifted_b{b.residue+(9UL<<(n%32))*mpz_get_ui(y.get_mpz_t()),b.bound+2};
        if(!shifted.possible()||!shifted_b.possible())throw std::logic_error("bad carry");
        bool hit=known(y,a,e.N);
        if(hit&&(!m.possible()||!b.possible()))throw std::logic_error("unsafe cut");
        mix+=m.possible();rad+=b.possible();neg+=!hit;
    }
    std::cout<<n<<",40,"<<mix<<','<<rad<<','<<neg<<",match"<<std::endl;
}
static void complete(Params p){
    auto n=p.n;
    Reference ref(n);
    Z start=trace_start(n),a=target(n);
    ref.x=start;
    for(unsigned i=0;i<n-4;++i)ref.step();
    Z x=ref.x;
    auto cut=radix_cut(x,n,false);
    ref.step();
    bool hit=known(ref.x,a,ref.N);
    ref.step();
    if(hit!=(ref.x==0)||(hit&&!cut.possible()))throw std::logic_error("rejected full test");
    long long base=0,fast=0,tail=0,scan=0;
    bool native=n>=16*(1u<<p.l);
    Cut test{};
    bool success=false;
    for(unsigned j=0;j<2;++j){
        Exact t(p,true);
        t.load(start);
        long long time=ns([&]{
            for(unsigned i=0;i<n-4;++i)t.step();
            if(j==0){
                tail=ns([&]{t.step();success=known(t.residue(),a,t.N);});
            }else{
                scan=ns([&]{
                    test=native?mixed_cut(t,false):radix_cut(t.residue(),n,false);
                    success=test.possible();
                    if(success){t.step();success=known(t.residue(),a,t.N);}
                });
            }
        });
        if(success!=hit)throw std::logic_error("full mismatch");
        if(j)fast=time;else base=time;
    }
    std::cout<<n<<','<<cut.residue<<','<<cut.bound<<','<<cut.possible()<<','<<hit<<','
             <<native<<','<<test.residue<<','<<test.bound<<','<<test.possible()<<','
             <<base<<','<<fast<<','<<tail<<','<<scan<<",match"<<std::endl;
}
int main(int argc,char**argv){
    if(argc!=3)throw std::invalid_argument("fields.csv bench|stress|full");
    std::string m=argv[2];
    if(m=="stress")std::cout<<"n,tests,mixed_pass,radix_pass,nonroots,status\n";
    if(m=="full")std::cout<<"n,low,limit,pass,prime,native,test_low,test_limit,test_pass,base_ns,gate_ns,tail_ns,scan_ns,status\n";
    for(auto p:parameters(argv[1])){
        if(m=="bench"&&p.l==23)benchmark(p);
        if(m=="stress"&&p.n%2&&p.n>=16*(1u<<p.l)&&p.n<=17*(1u<<p.l)&&p.n%32<=27)stress(p);
        if(m=="full"&&p.n<=83415)complete(p);
    }
}
