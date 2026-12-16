#pragma once
// Keep early steps as exact fractions, then expand their reduction in parallel.
#include "mixed_ntt.hpp"
struct Rat{
    Z num,den;
    void step(){num=num*num-2*den*den;den*=den;}
    Z convert(unsigned n,const Z& N,unsigned jobs)const{
        Z u,pow2,inv;
        mpz_set_ui(u.get_mpz_t(),2);
        mpz_powm_ui(pow2.get_mpz_t(),u.get_mpz_t(),n,den.get_mpz_t());
        Z r=9*pow2-1;
        if(!mpz_invert(inv.get_mpz_t(),r.get_mpz_t(),den.get_mpz_t()))throw std::domain_error("denominator");
        Z c=(-num*inv)%den;
        if(c<0)c+=den;
        Z x;
        if(!jobs){
            Z a=num+c*N;
            mpz_divexact(x.get_mpz_t(),a.get_mpz_t(),den.get_mpz_t());
        }else{
            if(jobs&(jobs-1))throw std::domain_error("power of two");
            const unsigned size=n/(64*jobs),bits=64*size,h=n-jobs*bits;
            if(size==0)throw std::domain_error("empty block");
            std::vector<Z> rem(jobs);
            Z top=(9*c)<<h,head;
            mpz_fdiv_qr(head.get_mpz_t(),rem[0].get_mpz_t(),top.get_mpz_t(),den.get_mpz_t());
            Z factor;
            mpz_powm_ui(factor.get_mpz_t(),u.get_mpz_t(),bits,den.get_mpz_t());
            for(unsigned k=1;k<jobs;k*=2){
                parallel(k,[&](unsigned j){rem[k+j]=(rem[j]*factor)%den;});
                if(2*k<jobs)factor=factor*factor%den;
            }
            std::vector<U> words(jobs*size);
            Z tail;
            parallel(jobs,[&](unsigned i){
                Z a=rem[i]<<bits,q;
                if(i+1==jobs)mpz_fdiv_qr(q.get_mpz_t(),tail.get_mpz_t(),a.get_mpz_t(),den.get_mpz_t());
                else mpz_fdiv_q(q.get_mpz_t(),a.get_mpz_t(),den.get_mpz_t());
                if(mpz_size(q.get_mpz_t())>size)std::abort();
                size_t count;
                mpz_export(words.data()+(jobs-i-1)*size,&count,-1,sizeof(U),0,0,q.get_mpz_t());
            });
            Z adj=num-c+tail;
            if(adj%den!=0)throw std::logic_error("carry correction");
            mpz_import(x.get_mpz_t(),words.size(),-1,sizeof(U),0,0,words.data());
            x+=(head<<(jobs*bits))+(adj/den);
        }
        if(x<0)x+=N;
        if(x>=N)x-=N;
        return x;
    }
};
