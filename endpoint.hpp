// One-sided projection tests. They only disprove proposed terminal congruences.
#pragma once
#include "mixed_ntt.hpp"

struct Cut {
    U residue,bound;
    bool possible()const{return residue<=bound || (0-residue)<=bound;}
};

// Covers both signs x^2=2 +/- a for a divisible by 2^64, and x^2=2.
inline Cut mixed_cut(const Layout& e,bool threaded){
    const unsigned D=e.D,h=D/2,n=e.n;
    if(n<16*D||n>24*D||D<16||n%2==0||e.l>23)
        throw std::invalid_argument("need an odd exponent with 16-24 bits per slot");
    unsigned jobs=threaded && D>=(1u<<16)?64:1;
    std::array<U,64> v{};
    auto d=e.digits.data();
    auto w=e.width.data();
    parallel(jobs,[&](unsigned t){
        unsigned start=4+t*(h-3)/jobs,end=4+(t+1)*(h-3)/jobs;
        U acc=0;
        for(unsigned i=start;i<end;++i){
            U z=U(d[D+3-i]);
            z=(z<<w[i-3])+U(d[D+2-i]);
            z=(z<<w[i-2])+U(d[D+1-i]);
            z=(z<<w[i-1])+U(d[D-i]);
            acc+=U(d[i])*z;
        }
        v[t]=acc;
    });
    U half_sum=0;
    for(unsigned t=0;t<jobs;t++)half_sum+=v[t];
    for(unsigned i=1;i<=3;++i){
        U z=0;
        for(unsigned a=i;a--;){
            z=U(d[D+a-i])+(z<<w[i-1-a]);
        }
        half_sum+=U(d[i])*z;
    }
    // Correct the central diagonal and the pairs where both indices exceed h.
    U H=12*half_sum-10*U(d[h])*U(d[h]);
    auto term=[&](unsigned i,unsigned j){
        unsigned s=e.offset(i)+e.offset(j)-n;
        return s>=64?U(0):9*(U(d[i])*U(d[j])<<s);
    };
    H+=term(h+1,h+1)+2*term(h+1,h+2);
    U x=d[0];
    for(unsigned i=1;i<4&&e.offset(i)<64;++i)x+=3*(U(d[i])<<e.offset(i));
    unsigned b=n/D;
    U limit=6*W(D+16)*(1UL<<(2*b))/((1UL<<b)-1)+2;
    return {2-x*x-H,limit};
}

// For the standard GMP layout x=Sum x_i*2^(32i), where N=c*2^(32m)-1.
inline Cut radix_cut(const Z& x,unsigned n,bool threaded){
    const unsigned m=n/32,e=n%32;
    const U c=U(9)<<e;
    if(m<4||m>=(1u<<24)||x<0||mpz_sizeinbase(x.get_mpz_t(),2)>n+4)
        throw std::invalid_argument("unsupported width");
    static_assert(GMP_NUMB_BITS==64);
    const auto z=mpz_limbs_read(x.get_mpz_t());
    const size_t len=mpz_size(x.get_mpz_t());
    auto word=[&](unsigned j)->U{
        return j/2<len?uint32_t(z[j/2]>>(32*(j%2))):0;
    };
    const U top=word(m)+(word(m+1)<<32);
    if(top>=c)throw std::invalid_argument("input outside digit range");
    auto get=[&](unsigned j)->U{return j==m?top:word(j);};
    unsigned jobs=threaded&&m>65536?64:1;
    std::array<U,64> v{};
    parallel(jobs,[&](unsigned t){
        unsigned start=t*(m/2+1)/jobs,end=(t+1)*(m/2+1)/jobs;
        U acc=0;
        for(unsigned i=start;i<end;++i)
            acc+=get(i)*(get(m-i)+(i?(get(m+1-i)<<32):0));
        v[t]=acc;
    });
    U H=0;
    for(unsigned j=0;j<jobs;++j)H+=2*v[j];
    if(m%2)H+=(get((m+1)/2)*get((m+1)/2))<<32;
    else H-=get(m/2)*get(m/2);
    U lo=len?z[0]:0;
    return {c*(2-lo*lo)-H,(U(m+2)<<32)+2*c+4};
}
