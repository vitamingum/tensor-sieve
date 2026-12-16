// Local scalar exact links and a Proth-only random contraction. All residues
// enter and leave these routines in fixed-width little-endian representation.
#include "proth_kernel.hpp"
#include <cstring>
#include <optional>
static Z read_value(const unsigned char *b, unsigned width, const Z& N){
    Z x;
    mpz_import(x.get_mpz_t(),width,-1,1,0,0,b);
    if(x>=N) throw std::invalid_argument("noncanonical input");
    return x;
}
static void store(unsigned char* dest, unsigned width,const Z& x){
    if(x<0 || mpz_sizeinbase(x.get_mpz_t(),2)>8*width)throw std::invalid_argument("bad size");
    std::memset(dest,0,width);
    mpz_export(dest,nullptr,-1,1,0,0,x.get_mpz_t());
}
extern "C" int trace9(unsigned n, unsigned steps, unsigned width,
                       const unsigned char* src,unsigned char* dest){
    if(n<13||n>200000||steps>n||width!=(n+11)/8)return 1;
    try{
        Z N=(Z(9)<<n)-1;
        Z a=read_value(src,width,N),sq,hi;
        for(unsigned i=0;i<steps;++i){
            sq=a*a;
            mpz_fdiv_q_2exp(hi.get_mpz_t(),sq.get_mpz_t(),n);
            Limb rem=mpz_fdiv_q_ui(hi.get_mpz_t(),hi.get_mpz_t(),9);
            mpz_fdiv_r_2exp(a.get_mpz_t(),sq.get_mpz_t(),n);
            a+=Z(rem)<<n;
            a+=hi;
            a-=2;
            if(a<0)a+=N;
            if(a>=N)a-=N;
        }
        store(dest,width,a);
        return 0;
    }catch(...){return 2;}
}

// Windowed multi-exponentiation using unsigned Pippenger buckets.
// Weights are positive 129-bit integers stored in 17 bytes, with the last 1.
static Kernel product(const std::vector<Kernel>& bases,unsigned start,unsigned count,
                      const unsigned char* weights,unsigned w,const Kernel& one){
    Kernel result=one;
    const unsigned bins=1u<<w;
    std::vector<std::optional<Kernel>> points(bins);
    std::vector<unsigned char> used(bins);
    for(int bit=((129-1)/w)*w;bit>=0;bit-=w){
        result.squares(w);
        std::fill(used.begin(),used.end(),0);
        unsigned maxidx=0;
        for(unsigned i=0;i<count;++i){
            const unsigned char* a=weights+17*i;
            unsigned j=bit/8;
            unsigned digit=a[j];
            if(j<16)digit|=unsigned(a[j+1])<<8;
            digit=(digit>>(bit%8))&(bins-1);
            if(!digit)continue;
            maxidx=std::max(maxidx,digit);
            if(!used[digit]){
                points[digit].emplace(bases[i+start]);
                used[digit]=1;
            }else points[digit]->multiply(bases[i+start]);
        }
        if(!maxidx)continue;
        Kernel running=*points[maxidx];
        result.multiply(running);
        while(--maxidx){
            if(used[maxidx])running.multiply(*points[maxidx]);
            result.multiply(running);
        }
    }
    return result;
}
extern "C" int combine_proth(unsigned n,unsigned long k,unsigned width,unsigned m,
                              unsigned w,const unsigned char* proof,const unsigned char* weights,
                              unsigned char* output){
    if(n<64||n>200000||!k||((k<<(n%64))>>(n%64))!=k||w<1||w>8||m<1||m>4096)return 1;
    try{
        Z N=(Z(k)<<n)+1;
        if(width!=(mpz_sizeinbase(N.get_mpz_t(),2)+7)/8)return 2;
        Kernel one(n,k);
        one.set(1,N);
        std::vector<Kernel> bases;
        bases.reserve(m+1);
        for(unsigned i=0;i<=m;++i){
            bases.emplace_back(n,k);
            bases.back().set(read_value(proof+i*width,width,N),N);
        }
        for(unsigned side:{0,1}){
            auto v=product(bases,side,m,weights,w,one);
            store(output+side*width,width,v.finish());
        }
        return 0;
    }catch(...){return 3;}
}
