// Project the next residue to 64 bits. Narrow the carry with four high coefficients.
#include "endpoint.hpp"
using J=__int128_t;
struct Window{
    Cut cut;
    I lo,hi;
    bool resolved()const{return lo==hi;}
    U word()const{
        if(!resolved()) throw std::logic_error("ambiguous carry");
        return U(lo)-cut.residue;
    }
};
static Window next_word(const Layout& a){
    const unsigned D=a.D,n=a.n;
    if(n/D!=16) throw std::invalid_argument("requires 16-17 binary bits per slot");
    Cut cut=mixed_cut(a,true);
    unsigned jobs=D>=65536?64:1;
    std::array<std::array<I,4>,64> parts{};
    const auto *d=a.digits.data();
    auto v=[&](unsigned i){return unsigned(i!=0)+unsigned(i>D/2);};
    parallel(jobs,[&](unsigned t){
        for(unsigned h=1;h<=4;h++){
            unsigned k=D-h,u=a.offset(k),count=k/2+1;
            I sum=0;
            for(unsigned i=t*count/jobs;i<(t+1)*count/jobs;i++){
                unsigned j=k-i;
                unsigned shift=a.offset(i)+a.offset(j)-u;
                I weight=(v(i)+v(j)==2?1:3)<<shift;
                sum+=weight*(1+(i!=j))*I(d[i])*d[j];
            }
            parts[t][h-1]=sum;
        }
    });
    const unsigned T=4*n/D;
    J P=0;
    for(unsigned h=1;h<=4;h++){
        I c=0;
        for(unsigned t=0;t<jobs;t++) c+=parts[t][h-1];
        // A few ordered pairs at 2D-h wrap onto this same coefficient.
        for(unsigned i=D-h+1;i<D;++i){
            unsigned j=2*D-h-i;
            unsigned shift=a.offset(i)+a.offset(j)-n-a.offset(D-h);
            c+=(I(1)<<shift)*I(d[i])*d[j];
        }
        P+=J(c)*(J(1)<<(T-h*n/D));
    }
    // Arithmetic right shifts on the target platform implement floor division.
    static_assert((J(-1)>>1)==-1);
    return {cut,I((P-cut.bound)>>T),I((P+cut.bound)>>T)};
}
static U low(const Z& x){return mpz_get_ui(x.get_mpz_t());}
static void history(Params p,std::ostream& out,bool boundary){
    Layout a(p);
    for(unsigned seed=0;seed<2;++seed){
        Reference r(p.n);
        if(boundary)r.x=(Z(3)<<((p.n-1)/2))+2+(Z(3*seed)<<((p.n+1)/4+8));
        else r.x=345946302+(Z(9*seed)<<64);
        for(unsigned i=0;i<(boundary?2u:22u);i++){
            a.load(r.x);
            auto cut=radix_cut(r.x,p.n,true);
            auto w=next_word(a);
            out<<p.n<<','<<seed<<','<<i<<','<<low(r.x)<<','<<cut.residue<<','<<w.cut.residue
               <<','<<w.lo<<','<<w.hi;
            r.step();
            if(w.resolved()&&w.word()!=low(r.x))throw std::logic_error("history mismatch");
            out<<','<<low(r.x)<<std::endl;
        }
    }
}
static void check(Params p,std::ostream& out){
    Exact e(p,true); Reference r(p.n);
    gmp_randclass rng(gmp_randinit_mt);rng.seed(375+e.n);
    for(unsigned i=0;i<(e.l==23?30:220);i++){
        Z x=rng.get_z_range(e.N);
        if(i<3)x=i;
        if(i>=3&&i<6)x=e.N-(i-2);
        if(i==6)x=Z(3)<<((e.n+1)/2);
        if(i==7)x=e.N-(Z(3)<<((e.n+1)/2));
        e.load(x);
        if(i>=8&&i<12){
            for(unsigned j=0;j<e.D;j++){
                int lim=(e.extra(j)?3:1)<<(e.width[j]-1);
                bool neg=i==8||(i==10&&j%2)||(i==11&&j%5==1);
                e.digits[j]=neg?-lim:lim-1;
            }
            x=e.residue();
        }
        r.x=x;r.step();
        Window w{};
        long long tw=0,ts=0;
        auto proj=[&]{tw=ns([&]{w=next_word(e);});};
        auto full=[&]{ts=ns([&]{e.step();});if(e.residue()!=r.x)throw std::logic_error("full mismatch");};
        if(i%2&&i>=12){full();e.load(x);proj();}
        else {proj();full();}
        U word=low(r.x);
        if(w.hi<w.lo||w.hi-w.lo>1||(word!=U(w.lo)-w.cut.residue&&word!=U(w.hi)-w.cut.residue))
            throw std::logic_error("projection mismatch");
        out<<p.n<<','<<i<<','<<(i<12?"stress":"dense")<<','<<tw<<','<<ts<<','<<w.cut.residue
           <<','<<w.lo<<','<<w.hi<<','<<word<<std::endl;
    }
}
int main(int argc,char**argv){
    if(argc!=5)return 2;
    std::ofstream hist(argv[2]),bench(argv[3]),boundary(argv[4]);
    for(auto f:{&hist,&boundary})*f<<"n,perturbed,rung,low,radix,mixed,lo,hi,next_low\n";
    bench<<"n,rep,kind,window_ns,step_ns,mixed,lo,hi,next_low\n";
    for(auto p:parameters(argv[1]))if(p.l==14||p.l==23){
        if(p.l==23)history(p,hist,false);
        history(p,boundary,true);
        check(p,bench);
    }
    return (!hist||!bench||!boundary)?1:0;
}
