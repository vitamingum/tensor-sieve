// Deterministic candidate selection from a stream of (height,odd part).
// Joint mode uses one trace modulo the product. Split mode times two traces.
#include <gmpxx.h>
#include <chrono>
#include <iostream>
#include <stdexcept>
#include <string>

using Z=mpz_class;
using U=unsigned long;
using Clock=std::chrono::steady_clock;

static Z residue(const Z& n,const Z& m){
    Z r;
    mpz_mod(r.get_mpz_t(),n.get_mpz_t(),m.get_mpz_t());
    return r;
}

// T_0 = 2, T_1 = w. The pair (T_j,T_{j+1}) doubles without fractions.
static Z start(U j,const Z& m){
    Z inv;
    if(!mpz_invert(inv.get_mpz_t(),Z(13).get_mpz_t(),m.get_mpz_t()))
        throw std::runtime_error("noninvertible denominator");
    Z w=residue(10*inv,m),a=2,b=w;
    U top=1;
    while(top<=j/2)top*=2;
    for(U bit=top;bit;bit>>=1){
        Z mid=residue(a*b-w,m);
        if(j&bit){b=residue(b*b-2,m);a=mid;}
        else{a=residue(a*a-2,m);b=mid;}
    }
    return a;
}

static Z trace(U h,U j,const Z& modulus){
    Z a=start(j,modulus),tmp;
    for(U k=0;k<h-2;k++){
        tmp=a*a;
        tmp-=2;
        mpz_mod(a.get_mpz_t(),tmp.get_mpz_t(),modulus.get_mpz_t());
    }
    return a;
}

static unsigned joint(U h,U j){
    Z t=Z(j)<<h, c=t*t-1;
    Z value=trace(h,j,c),g;
    mpz_gcd(g.get_mpz_t(),value.get_mpz_t(),c.get_mpz_t());
    if(g==1)return 0;
    if(g==t-1)return 1;
    if(g==t+1)return 2;
    if(g==c)return 3;
    throw std::runtime_error("partial divisor");
}

static unsigned split(U h,U j){
    Z t=Z(j)<<h;
    return (trace(h,j,t-1)==0?1:0) | (trace(h,j,t+1)==0?2:0);
}

#ifndef PAIRED_KERNELS_ONLY
int main(int argc,char** argv){
    try{
        std::string mode=argc==2?argv[1]:"";
        if(mode!="joint" && mode!="compare")throw std::runtime_error("use joint or compare with h j lines");
        U h,j;
        std::cout<<"h,j,mask,joint_ns,split_ns\n";
        unsigned index=0;
        while(std::cin>>h>>j){
            if(h<3 || h>50000 || !j || !(j&1) || Z(j)+2>=(Z(1)<<h))
                throw std::runtime_error("invalid height or multiplier");
            U c=j%13;
            for(U i=0;i<h%12;i++)c=2*c%13;
            if(c!=6 && c!=7)throw std::runtime_error("center mod 13");
            long long joint_ns=0,split_ns=0;
            unsigned result=0,other=0;
            auto time_one=[&](auto fn,long long& ns){
                auto begin=Clock::now();
                unsigned verdict=fn(h,j);
                ns=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-begin).count();
                return verdict;
            };
            bool swap=(index++%2==1);
            if(mode=="compare" && swap)other=time_one(split,split_ns);
            result=time_one(joint,joint_ns);
            if(mode=="compare" && !swap)other=time_one(split,split_ns);
            if(mode=="compare" && other!=result)throw std::runtime_error("split comparison");
            std::cout<<h<<','<<j<<','<<result<<','<<joint_ns<<','<<split_ns<<std::endl;
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
#endif
