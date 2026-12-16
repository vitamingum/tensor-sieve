#include <cstring>
// Optional native backend for the Python order-check experiment.
// Callers pass nonnegative canonical residues in fixed-width little-endian arrays.
#include "proth_kernel.hpp"
struct Pair { Z a,b; };
static Z fold(Z v,unsigned n,const Z& t){
    Z hi;
    mpz_fdiv_q_2exp(hi.get_mpz_t(),v.get_mpz_t(),n);
    mpz_fdiv_r_2exp(v.get_mpz_t(),v.get_mpz_t(),n);
    v+=hi;
    while(v>=t) v-=t;
    return v;
}
static Pair product(const Pair& x,const Pair& y,unsigned n,const Z& t){
    Z a=x.a*y.a,b=x.b*y.b;
    Z c=(x.a+x.b)*(y.a+y.b)-a-b;
    return {fold(fold(a,n,t)+3*fold(b,n,t),n,t),fold(c,n,t)};
}
static Pair square(const Pair& x,unsigned n,const Z& t){
    // Only used on norm-one elements, after the Python membership check.
    Z a=fold(x.a*x.a,n,t);
    Z b=fold(x.a*x.b,n,t);
    a=2*a-1;
    if(a<0) a+=t;
    if(a>=t) a-=t;
    b*=2;
    if(b>=t) b-=t;
    return {a,b};
}
extern "C" int order_op(unsigned n,unsigned long k,unsigned width,
    const unsigned char* src,unsigned char* out,const unsigned char* exp,unsigned bytes,
    unsigned steps){
    if(n<7 || n>200000 || width<1 || width>26000 || bytes>64 || steps>n) return 1;
    try{
        Z t=k ? Z((Z(k)<<n)+1) : Z((Z(1)<<n)-1);
        if(width!=(mpz_sizeinbase(t.get_mpz_t(),2)+7)/8) return 2;
        auto read=[&](unsigned j){
            Z v;
            mpz_import(v.get_mpz_t(),width,-1,1,0,0,src+j*width);
            if(v>=t) throw std::invalid_argument("bad input");
            return v;
        };
        auto write=[&](unsigned j,const Z& v){
            if(v<0||v>=t) throw std::runtime_error("out of range");
            std::memset(out+j*width,0,width);
            mpz_export(out+j*width,nullptr,-1,1,0,0,v.get_mpz_t());
        };
        Z e;
        if(bytes) mpz_import(e.get_mpz_t(),bytes,-1,1,0,0,exp);
        const auto bit=[&](int j){return mpz_tstbit(e.get_mpz_t(),j);};
        int top=static_cast<int>(mpz_sizeinbase(e.get_mpz_t(),2))-1;
        if(k){
            Z x=read(0);
            if(n>=64 && ((k<<(n%64))>>(n%64))==k) {
                Kernel state(n,k);
                if(!bytes){
                    state.set(x,t);
                    state.squares(steps);
                }else{
                    Kernel base(n,k);
                    base.set(x,t);
                    state.set(1,t);
                    for(int i=top;i>=0;--i){
                        state.squares(1);
                        if(bit(i)) state.multiply(base);
                    }
                    base.set(read(1),t);
                    state.multiply(base);
                }
                write(0,state.finish());
            }else if(!bytes) write(0,power(x,Z(1)<<steps,t));
            else write(0,(power(x,e,t)*read(1))%t);
        }else{
            Pair base{read(0),read(1)},state=base;
            if(!bytes){
                for(unsigned i=0;i<steps;i++) state=square(state,n,t);
            }else{
                state={1,0};
                for(int i=top;i>=0;--i){
                    state=square(state,n,t);
                    if(bit(i)) state=product(state,base,n,t);
                }
                state=product(state,{read(2),read(3)},n,t);
            }
            write(0,state.a); write(1,state.b);
        }
        return 0;
    }catch(...){return 3;}
}

// Independent scalar Lucas-Lehmer control. Uses the same GMP integer library.
extern "C" int order_ll(unsigned p) {
    if(p<7 || p>200000 || p%2==0) return -1;
    try {
        Z t=(Z(1)<<p)-1, x=4, y,h;
        for(unsigned j=0;j<p-2;++j){
            y=x*x;
            mpz_fdiv_q_2exp(h.get_mpz_t(),y.get_mpz_t(),p);
            mpz_fdiv_r_2exp(x.get_mpz_t(),y.get_mpz_t(),p);
            x+=h;
            x-=2;
            if(x<0) x+=t;
            if(x>=t) x-=t;
        }
        return x==0?1:0;
    } catch(...){ return -1; }
}
