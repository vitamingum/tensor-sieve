#pragma once
// Shared single-limb Proth Montgomery arithmetic.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <utility>
#include <string>
using Z=mpz_class;
using Limb=mp_limb_t;
using Wide=__uint128_t;
using Clock=std::chrono::steady_clock;
static_assert(GMP_NUMB_BITS==64 && sizeof(Limb)==8 && sizeof(unsigned long)==8);
inline Z power(const Z& a,const Z& b,const Z& t) {
    Z x;
    mpz_powm(x.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t(),t.get_mpz_t());
    return x;
}
class Kernel {
    const size_t m;
    const Limb K;
    std::vector<Limb> x,y;
    void reduce(){
        // Y = U*B^m + L. First form U-K*L in place in the upper m+2 limbs.
        Limb* u=y.data()+m;
        Limb b=mpn_submul_1(u,y.data(),m,K);
        // u[0] is the digit D used to subtract D*t. Its low part cancels.
        Wide hi=(Wide(u[m+1])<<64)|u[m];
        Wide take=Wide(K)*u[0]+b;
        Wide diff=hi-take;
        u[m]=Limb(diff);
        u[m+1]=Limb(diff>>64);
        // Drop one limb. Result lies strictly between -t and t.
        std::copy_n(u+1,m+1,x.data());
        if(hi<take){
            mpn_add_1(x.data(),x.data(),m+1,1);
            x[m]+=K;
        }
    }
public:
    Kernel(unsigned n, unsigned long k):m(n/64),K(k<<(n%64)),x(m+1),y(2*m+2){
        if(!m||!k||(K>>(n%64))!=k) throw std::invalid_argument("does not fit one limb");
    }
    void set(const Z& a,const Z& t){
        // Multiply by B first, then use K*B^m = -1 (mod t).
        // This avoids a double-width division in Montgomery conversion.
        Z v=(a<<64)%t, w;
        if(v<0) v+=t;
        Limb rem=mpz_fdiv_q_ui(w.get_mpz_t(),v.get_mpz_t(),K);
        w=(Z(rem)<<(64*m))-w;
        if(w<0) w+=t;
        std::fill(x.begin(),x.end(),0);
        mpz_export(x.data(),nullptr,-1,sizeof(Limb),0,0,w.get_mpz_t());
    }
    void squares(unsigned steps){
        for(unsigned j=0;j<steps;j++){
            mpn_sqr(y.data(),x.data(),m+1);
            reduce();
        }
    }
    void multiply(const Kernel& other){
        if(m!=other.m || K!=other.K) throw std::invalid_argument("wrong modulus");
        mpn_mul_n(y.data(),x.data(),other.x.data(),m+1);
        reduce();
    }
    Z finish(){
        std::fill(y.begin(),y.end(),0);
        std::copy(x.begin(),x.end(),y.begin());
        reduce(); // Remove the Montgomery factor.
        Z out;
        mpz_import(out.get_mpz_t(),m+1,-1,sizeof(Limb),0,0,x.data());
        return out;
    }
};
inline Z fast(unsigned n,unsigned long k,const Z& t,const Z& a,unsigned steps){
    Kernel w(n,k);
    w.set(a,t);
    w.squares(steps);
    return w.finish();
}
