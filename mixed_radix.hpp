// Exact mixed-radix coordinates for Z/(9*2^n-1), or Z/(81*2^n-1)
// when holding a pair. D=2^l slots.
#pragma once
#include <gmpxx.h>
#include <dispatch/dispatch.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <vector>
#include <string>
#include <memory>
using U=uint64_t;
using I=int64_t;
using W=__uint128_t;
using Z=mpz_class;
using Clock=std::chrono::steady_clock;
template<class F> static long long ns(F f){
    auto start=Clock::now();
    f();
    return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start).count();
}
template<class F> static void parallel(unsigned tasks,F f){
    if(tasks==1){ f(0);return;}
    dispatch_apply_f(tasks,dispatch_get_global_queue(DISPATCH_QUEUE_PRIORITY_DEFAULT,0),
        &f,[](void* ctx,size_t i){(*static_cast<F*>(ctx))(unsigned(i));});
}
struct Params{
    unsigned n,l;
    U p,root,twist,bound;
};
inline std::vector<Params> parameters(const char* file,bool wide=false){
    std::ifstream f(file);
    if(!f)throw std::runtime_error("missing parameters");
    std::string row;
    std::getline(f,row);
    std::vector<Params> cases;
    while(std::getline(f,row)){
        std::replace(row.begin(),row.end(),',',' ');
        std::stringstream s(row);
        Params a{};
        if(!(s>>a.n>>a.l>>a.p>>a.root>>a.twist>>a.bound)||a.l<3||a.l>24||
            a.n<2*(1u<<a.l)||a.n>(wide?46u:24u)*(1u<<a.l))
            throw std::invalid_argument("bad row");
        cases.push_back(a);
    }
    return cases;
}
struct Layout{
    const unsigned n,l,D,half,span;
    const Z N;
    std::vector<unsigned char> width;
    std::vector<int32_t> digits;
    explicit Layout(Params q,bool paired=false):n(q.n),l(q.l),D(1u<<l),half(D/2),
                              span(D/(paired?4:2)),N((Z(paired?81:9)<<n)-1),
                              width(D),digits(D){
        for(unsigned i=0;i<D;i++)width[i]=offset(i+1)-offset(i);
    }
    unsigned offset(unsigned i)const{return (U(i)*n+D-1)>>l;}
    bool extra(unsigned i)const{return (i&(span-1))==0;}
    static I third(I x){return x/3-(x%3<0);}
    I set(unsigned i,I x){
        unsigned b=width[i];
        const bool triple=extra(i);
        I r=I(1)<<b;
        if(triple)r*=3;
        I c=(x+(r>>1))>>b;
        if(triple)c=third(c);
        digits[i]=int32_t(x-c*r);
        return c;
    }
    void propagate(unsigned i,I c){
        for(unsigned j=0;c;++j){
            if(j>=2*D)throw std::runtime_error("carry did not terminate");
            unsigned k=(i+j)&(D-1);
            c=set(k,I(digits[k])+c);
        }
    }
    // Each span has radix 3*2^u. Put the ternary digit at its low end.
    void load(const Z& x){
        if(x<0||x>=N)throw std::invalid_argument("noncanonical input");
        Z value=x;
        I carry=0;
        for(unsigned j=0;j<D;j+=span){
            unsigned b=offset(j+span)-offset(j);
            Z top,lo;
            mpz_fdiv_q_2exp(top.get_mpz_t(),value.get_mpz_t(),b);
            mpz_fdiv_r_2exp(lo.get_mpz_t(),value.get_mpz_t(),b);
            U rem=mpz_fdiv_q_ui(value.get_mpz_t(),top.get_mpz_t(),3);
            lo+=Z(static_cast<unsigned long>(rem))<<b;
            unsigned t=mpz_fdiv_q_ui(lo.get_mpz_t(),lo.get_mpz_t(),3);
            for(unsigned i=j,bit=0;i<j+span;++i){
                unsigned w=width[i],shift=bit%64;
                U digit=mpz_getlimbn(lo.get_mpz_t(),bit/64)>>shift;
                if(shift+w>64)digit|=mpz_getlimbn(lo.get_mpz_t(),bit/64+1)<<(64-shift);
                digit&=(U(1)<<w)-1;
                carry=set(i,carry+I(i==j?3*digit+t:digit));
                bit+=w;
            }
        }
        propagate(0,carry);
    }
    Z residue()const{
        Z x=0;
        for(unsigned end=D;end;end-=span){
            unsigned j=end-span,b=offset(end)-offset(j);
            std::vector<U> words((b+63)/64+1);
            I carry=0;
            for(unsigned i=j,bit=0;i<end;++i){
                I v=I(digits[i])+carry;
                if(i==j)v=third(v);
                unsigned w=width[i],shift=bit%64;
                U low=U(v)&((U(1)<<w)-1);
                carry=v>>w;
                words[bit/64]|=low<<shift;
                if(shift+w>64)words[bit/64+1]|=low>>(64-shift);
                bit+=w;
            }
            Z y;
            mpz_import(y.get_mpz_t(),words.size(),-1,8,0,0,words.data());
            x=3*(((x+long(carry))<<b)+y)+(digits[j]-3*long(third(digits[j])));
        }
        mpz_mod(x.get_mpz_t(),x.get_mpz_t(),N.get_mpz_t());
        return x;
    }
};
// Independent specialized GMP control used throughout the earlier signed tests.
struct Reference{
    unsigned n;
    Z N,x,y,hi;
    explicit Reference(unsigned n):n(n),N((Z(9)<<n)-1){}
    void step(){
        y=x*x;
        mpz_fdiv_q_2exp(hi.get_mpz_t(),y.get_mpz_t(),n);
        U rem=mpz_fdiv_q_ui(hi.get_mpz_t(),hi.get_mpz_t(),9);
        mpz_fdiv_r_2exp(x.get_mpz_t(),y.get_mpz_t(),n);
        if(rem)x+=Z(static_cast<unsigned long>(rem))<<n;
        x+=hi;
        x-=2;
        if(x<0)x+=N;
        if(x>=N)x-=N;
    }
};
