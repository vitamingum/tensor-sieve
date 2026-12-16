// Time actual prefix bits on the two Kummer models. Same GMP backend throughout.
// Raw seed 82 in each model represents different points. Each gets its own
// unfactored reference, and a check against the other model after rotation.
#include "mixed_radix.hpp"

struct Line{Z x,z;};
struct Pair{Line p,q;};
constexpr unsigned long base=6469693230UL;
constexpr unsigned long seed=82;
static Z red(const Z&a,const Z&n){
    Z r;mpz_mod(r.get_mpz_t(),a.get_mpz_t(),n.get_mpz_t());return r;
}
static Z square(const Z&a,const Z&n){return red(a*a,n);}
static Line twice(const Line&P,const Z&n,int sign){
    Z x=square(P.x,n),z=square(P.z,n);
    return {square(x-sign*z,n),red(4*red(P.x*P.z,n)*(x+sign*z),n)};
}
static Pair reference(const Z&initial,const std::string&bits,const Z&n,int sign){
    Line a{initial,1},b=twice(a,n,sign);
    for(char bit:bits){
        if(bit=='1')std::swap(a,b);
        Z t=red(a.x*b.x-sign*a.z*b.z,n),s=red(a.x*b.z-a.z*b.x,n);
        Line c=twice(a,n,sign);
        b={square(t,n),red(initial*square(s,n),n)};
        a=std::move(c);
        if(bit=='1')std::swap(a,b);
    }
    return {a,b};
}
static bool same(const Line&a,const Line&b,const Z&n){
    Z g1,g2;
    mpz_gcd(g1.get_mpz_t(),a.x.get_mpz_t(),a.z.get_mpz_t());
    mpz_gcd(g2.get_mpz_t(),b.x.get_mpz_t(),b.z.get_mpz_t());
    return gcd(g1,n)==1&&gcd(g2,n)==1&&red(a.x*b.z-a.z*b.x,n)==0;
}
template<class F> static inline void layer(unsigned count,bool par,F func){
    if(par)parallel(count,func);
    else for(unsigned i=0;i<count;i++)func(i);
}
// The first layer of the plain formulas has five outputs. Two dot products
// each use one reduction, as in the reference. The factored layer has four.
static Pair walk(Pair a,const std::string&bits,const Z&n,unsigned method){
    bool par=method==1||method==4;
    bool plain=method<2||method==6;
    bool split=method==3||method==4;
    for(char bit:bits){
        if(bit=='1')std::swap(a.p,a.q);
        const Z &X=a.p.x,&Z0=a.p.z,&U=a.q.x,&V=a.q.z;
        Z A,B,C,D,E;
        if(plain){
            layer(5,par,[&](unsigned k){
                if(k==0)A=square(X,n);
                if(k==1)B=square(Z0,n);
                if(k==2){
                    if(method==6)C=red(X*U-Z0*V,n);
                    else C=red(X*U+Z0*V,n);
                }
                if(k==3)D=red(X*V-Z0*U,n);
                if(k==4)E=red(X*Z0,n);
            });
        }else if(!split){
            A=red((X+Z0)*(X-Z0),n);
            B=red(2*X*Z0,n);
            Z j=red(X*U,n),k=red(Z0*V,n);
            C=j+k;
            D=red((X-Z0)*(U+V),n)-j+k;
        }else{
            Z l=X+Z0,r=X-Z0;
            layer(4,par,[&](unsigned k){
                if(k==0)A=square(l,n);
                if(k==1)B=square(r,n);
                if(k==2)C=red(l*(U-V),n);
                if(k==3)D=red(r*(U+V),n);
            });
        }
        Pair b;
        layer(4,par,[&](unsigned k){
            if(k==0){
                if(method==6)b.p.x=square(A-B,n);
                else if(split)b.p.x=red(2*A*B,n);
                else b.p.x=square(A+B,n);
            }
            if(k==1){
                if(method==6)b.p.z=red(4*E*(A+B),n);
                else if(plain)b.p.z=red(4*E*(A-B),n);
                else if(split)b.p.z=red((A+B)*(A-B),n);
                else b.p.z=square(A-B,n);
            }
            if(k==2)b.q.x=split?square(C+D,n):square(C,n);
            if(k==3)b.q.z=split?red(seed*square(C-D,n),n):red(seed*square(D,n),n);
        });
        if(method==2){
            Z temp=b.p.x-b.p.z;
            b.p.x+=b.p.z;b.p.z=std::move(temp);
        }
        if(bit=='1')std::swap(b.p,b.q);
        a=std::move(b);
    }
    return a;
}
static void trial(unsigned h,unsigned steps,unsigned reps){
    Z m,K;
    mpz_ui_pow_ui(m.get_mpz_t(),base,2*h);
    Z n=m*m+1;
    K=m/base;
    const unsigned warm=12;
    std::string s=K.get_str(2).substr(1,warm+steps),bits=s.substr(warm);
    Pair start[2],expected[2];
    for(int i=0;i<2;i++){
        int sign=i?1:-1;
        start[i]=reference(seed,s.substr(0,warm),n,sign);
        expected[i]=reference(seed,s,n,sign);
    }
    // u = i*v conjugates the two models, with i=m mod n.
    auto rot=reference(seed*m,s,n,-1);
    rot.p.z=red(rot.p.z*m,n);
    rot.q.z=red(rot.q.z*m,n);
    if(!same(rot.p,expected[1].p,n)||!same(rot.q,expected[1].q,n))
        throw std::runtime_error("rotation check");
    Z sc=(n>>2)+1234567;
    for(unsigned rep=0;rep<reps;rep++){
        for(unsigned j=0;j<6;j++){
            unsigned id=(rep+j)%6;
            unsigned plus=id>=3;
            long long t;
            Z low;
            if(id==5){
                // Work comparator only. Two sequential squares per bit.
                Z v=sc;
                t=ns([&]{for(unsigned k=0;k<2*steps;k++)v=square(v,n);});
                low=v;
            }else{
                Pair got;
                t=ns([&]{got=walk(start[plus],bits,n,id);});
                if(!same(got.p,expected[plus].p,n)||!same(got.q,expected[plus].q,n))
                    throw std::runtime_error("wrong transition");
                low=got.p.x;
            }
            std::cout<<h<<','<<mpz_sizeinbase(n.get_mpz_t(),2)<<','<<warm<<','<<steps<<','
                     <<rep<<','<<id<<','<<t<<','<<mpz_fdiv_ui(low.get_mpz_t(),1000000007)<<std::endl;
        }
    }
}
static void record(){
    const unsigned h=1u<<20,warm=13;
    Z m,K;
    mpz_ui_pow_ui(m.get_mpz_t(),base,2*h);
    Z n=m*m+1;
    K=m/base;
    size_t bits=mpz_sizeinbase(K.get_mpz_t(),2);
    Z top=K>>(bits-warm-2);
    const std::string str=top.get_str(2);
    auto before=str.substr(1,warm),bit=str.substr(warm+1);
    Pair start;
    auto prep=ns([&]{start=reference(seed,before,n,1);});
    std::cerr<<"ready "<<str<<" "<<prep<<std::endl;
    std::cout<<"bits,k_bits,prefix,prep_ns,x_bits,z_bits,u_bits,v_bits,method,ns,x,z,u,v\n";
    auto size=[](const Z&x){return mpz_sizeinbase(x.get_mpz_t(),2);};
    auto word=[](const Z&x){return mpz_fdiv_ui(x.get_mpz_t(),1000000007);};
    Pair expected;
    for(unsigned mode:{6u,4u,3u}){
        Pair y;
        auto t=ns([&]{y=walk(start,bit,n,mode);});
        if(mode==6)expected=y;
        else{
            auto match=[&](const Line&z,const Line&r,unsigned scale){
                if(red(z.x-scale*r.x,n)!=0||red(z.z-scale*r.z,n)!=0)
                    throw std::runtime_error("full-width mismatch");
            };
            match(y.p,expected.p,bit=="0"?2:4);
            match(y.q,expected.q,bit=="0"?4:2);
        }
        std::cout<<size(n)<<','<<bits<<','<<str<<','<<prep<<','<<size(start.p.x)<<','
          <<size(start.p.z)<<','<<size(start.q.x)<<','<<size(start.q.z)<<','<<mode<<','<<t
          <<','<<word(y.p.x)<<','<<word(y.p.z)<<','<<word(y.q.x)<<','<<word(y.q.z)<<std::endl;
    }
}
int main(int argc,char**argv){
    if(argc==2&&std::string(argv[1])=="record"){record();return 0;}
    std::cout<<"h,bits,warm,steps,rep,method,ns,check\n";
    if(argc==2&&std::string(argv[1])=="quick"){trial(128,6,1);return 0;}
    if(argc!=1)return 2;
    trial(128,128,6);trial(1024,64,6);trial(8192,16,6);
}
