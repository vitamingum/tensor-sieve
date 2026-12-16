// Time new rational Lucas inputs and the existing integral test in the same kernel.
// The supplied seed choices are checked independently by octic_study.py.
#include "octic_fraction.hpp"

static Z fraction(const Z& top,const Z& bot,const Z& N){
    Z inv;
    Z r=N%bot;
    if(!mpz_invert(inv.get_mpz_t(),r.get_mpz_t(),bot.get_mpz_t()))
        throw std::invalid_argument("nonunit seed denominator");
    Z lift=(-top*inv)%bot;
    if(lift<0)lift+=bot;
    Z x;
    Z value=top+lift*N;
    mpz_divexact(x.get_mpz_t(),value.get_mpz_t(),bot.get_mpz_t());
    if(x<0||x>=N){
        mpz_mod(x.get_mpz_t(),x.get_mpz_t(),N.get_mpz_t());
    }
    return x;
}

static Z beta_input(int a,int b,const Z& N){
    Z x=1,y=0,q=1;
    for(unsigned i=0;i<18;i++){
        Z z=x*a-y*b;
        y=x*b+y*a;
        x=std::move(z);
        if(i%2==0)q*=a*a+b*b;
    }
    return fraction(2*x,q,N);
}

static void trial(Params p,int beta_a,int beta_b,int rep,int method,bool optimize){
    bool partial=p.n==136279843;
    unsigned n=p.n;
    unsigned extra=method==0?0:method==1?2:3;
    unsigned steps=(partial?128:n-3)-extra;
    unsigned gate=(n+5)/2; // an early value of 2 would require fallback
    unsigned warm=partial?(method==0?18:optimize?(method==1?11:14):0):0;
    long long setup=0,seed=0,iterate=0,extract=0;
    Z x,r,y;
    bool early=false,pass=false;
    std::unique_ptr<Exact> e;
    auto total=ns([&]{
        setup=ns([&]{e=std::make_unique<Exact>(p,true);});
        seed=ns([&]{
            if(method==0)x=(n==23647||n==35647)?2186871698UL:n==83415?1330670UL:345946302UL;
            else if(method==1)x=beta_input(beta_a,beta_b,e->N);
            else x=fraction(-3266,19683,e->N);
            Z start=x;
            if(warm&&method!=0){
                Rat z=method==1?Rat{Z("-14723556065195469233742"),Z("10923375902587206152921")}:Rat{Z(-3266),Z(19683)};
                for(unsigned j=0;j<warm;j++)z.step();
                start=z.convert(n,e->N,16);
            }else if(warm){
                Reference s(n);s.x=x;
                for(unsigned j=0;j<warm;j++)s.step();
                start=s.x;
            }
            e->load(start);
        });
        iterate=ns([&]{
            for(unsigned j=warm;j<steps;j++){
                e->step();
                if(method==2&&!partial&&j+1==gate)
                    early=e->residue()==2;
            }
        });
        extract=ns([&]{
            y=e->residue();
            if(!partial){
                Z A=Z(3)<<((n+1)/2);
                pass=(y==A||y==e->N-A);
                if(method==2)pass=pass||y==0||y==2||y==e->N-2;
            }
        });
    });
    if(!partial){
        Reference s(n);s.x=x;
        for(unsigned j=0;j<steps;j++)s.step();
        if(s.x!=y)throw std::logic_error("GMP mismatch");
        if(!early&&pass!=(n!=35653&&n!=83413))throw std::logic_error("unexpected fixture");
    }
    std::cout<<n<<','<<rep<<','<<method<<','<<beta_a<<','<<beta_b<<','<<steps<<','<<warm<<','
             <<mpz_get_ui(x.get_mpz_t())<<','<<mpz_get_ui(y.get_mpz_t())<<','
             <<mpz_fdiv_ui(y.get_mpz_t(),1000000007)<<','<<early<<','
             <<(partial?"prefix":early?"fallback":pass?"prime":"composite")<<','
             <<setup<<','<<seed<<','<<iterate<<','<<extract<<','<<total<<std::endl;
}
int main(int argc,char**argv){
    bool opt=argc==3&&std::string(argv[2])=="warm";
    if(argc!=2&&!opt)return 2;
    std::cout<<"n,rep,method,a,b,steps,warm,seed_low,low,mod1e9p7,early,status,setup_ns,seed_ns,loop_ns,extract_ns,total_ns\n";
    for(auto p:parameters(argv[1])){
        if(opt&&p.n!=136279843)continue;
        int a=0,b=0,reps=1;
        switch(p.n){
            case 136279843:a=5;b=16;reps=3;break;
            case 343:a=5;b=16;break;
            case 5893:case 23647:case 83413:a=5;b=8;break;
            case 35647:a=12;b=13;break;
            case 35653:a=4;b=9;break;
            case 83415:a=3;b=8;break;
            default:continue;
        }
        for(int i=0;i<reps;i++)for(int j=0;j<3;j++)trial(p,a,b,i,(i+j)%3,opt);
    }
}
