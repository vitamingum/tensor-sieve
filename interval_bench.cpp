// Median timing inputs for the interval search. The matching sequential
// scan and the interval algorithm share the same trace seed and reduction.
#include <gmpxx.h>
#include <chrono>
#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <vector>
using Z=mpz_class;
using U=unsigned long;
using Clock=std::chrono::steady_clock;
static U height(U k){return 6*k+3;}
static Z pair_mod(U k){return (Z(81)<<(2*height(k)))-1;}
static Z seed(const Z& m){
    Z a("-8483805110"),b("10604499373"),r;
    if(!mpz_invert(r.get_mpz_t(),b.get_mpz_t(),m.get_mpz_t()))throw std::runtime_error("inverse");
    return (a*r%m+m)%m;
}
static Z gcd_z(const Z& a,const Z& b){
    Z g;
    mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
    return g;
}
static void advance_trace(Z& x,U n,const Z& m){
    Z tmp;
    for(U i=0;i<n;i++){
        tmp=x*x-2;
        mpz_mod(x.get_mpz_t(),tmp.get_mpz_t(),m.get_mpz_t());
    }
}
struct Answer{U index=0;Z value=1;U steps=0;U probes=0;};

static Answer scan(U a,U b){
    Answer out;
    for(U k=a;k<=b;k++){
        Z m=pair_mod(k),x=seed(m);
        advance_trace(x,height(k)-2,m);
        out.steps+=height(k)-2;
        out.probes++;
        Z g=gcd_z(x,m);
        if(g>1){out.index=k;out.value=g;break;}
    }
    return out;
}

static Answer binary(U a,U b){
    Answer out;
    Z m=1;
    for(U k=a;k<=b;k++)m*=pair_mod(k);
    Z x=seed(m);
    U pos=height(a)-1;
    advance_trace(x,pos,m);
    out.steps=pos;
    Z base=gcd_z(x-2,m);
    U low=a,high=b+1;
    while(low<high){
        U mid=(low+high)/2,n=height(mid)-pos;
        Z y=x;
        advance_trace(y,n,m);
        out.steps+=n;
        out.probes++;
        Z g=gcd_z(y-2,m);
        if(g>base){
            out.index=mid;
            out.value=g/base;
            high=mid;
        }else{
            low=mid+1;
            pos=height(mid);
            x=std::move(y);
        }
    }
    return out;
}

int main(){
    try{
        std::cout<<"low,high,method,repeat,batch,ns_per_call,steps,probes,k,prime_product\n";
        U a,b,batch;
        while(std::cin>>a>>b>>batch){
            if(a<1 || b>1000 || b<a || b>=2*a || !batch)throw std::runtime_error("window");
            auto answer=scan(a,b);
            for(U repeat=0;repeat<=7;repeat++)for(U order=0;order<2;order++){
                bool use_binary=(order+repeat)%2;
                auto method=use_binary?binary:scan;
                const auto begin=Clock::now();
                Answer last;
                for(U i=0;i<batch;i++){
                    last=method(a,b);
                    if(last.index!=answer.index || last.value!=answer.value)throw std::runtime_error("mismatch");
                }
                const auto stop=Clock::now();
                const auto elapsed=std::chrono::duration_cast<std::chrono::nanoseconds>(stop-begin).count();
                if(repeat)std::cout<<a<<','<<b<<','<<(use_binary?"binary":"scan")<<','<<repeat<<','<<batch<<','
                    <<double(elapsed)/batch<<','<<last.steps<<','<<last.probes<<','<<last.index<<','<<last.value<<'\n';
            }
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
    return 0;
}
