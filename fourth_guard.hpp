// Upper bound for the coefficients of (x*x-2)^2-2 in the uncarried
// integral tensor. Assumes binary64 round-to-nearest. See FUSION.md.
#pragma once
#include "mixed_radix.hpp"
#include <cfenv>
#include <limits>
#include <utility>
struct Envelope {
    const unsigned n,l,D,K,m;
    const U C;
    const double half_product;
    const bool fixed;
    const double coarse;
    std::vector<double> weights,re,im,cr,si,sums;
    struct Phase{double a,b;};
    // T[u] approximates base^(u/2^bits). At most 23 selected factors.
    static std::vector<double> powers(double base,unsigned bits,unsigned skip=0){
        for(unsigned i=0;i<skip;++i)base=std::sqrt(base);
        std::vector<double> x(1u<<bits);
        x[0]=1;
        for(unsigned step=1u<<bits;step>1;){
            base=std::sqrt(base);
            step/=2;
            for(unsigned j=0;j<x.size();j+=2*step)x[j+step]=x[j]*base;
        }
        return x;
    }
    void angles(){
        cr.resize(m/2);si.resize(m/2);
        cr[0]=1;si[0]=0;
        Phase v={0,1}; // pi/2
        for(unsigned step=m/4;step;step/=2){
            for(unsigned j=0;j<m/2;j+=2*step){
                cr[j+step]=cr[j]*v.a-si[j]*v.b;
                si[j+step]=si[j]*v.a+cr[j]*v.b;
            }
            double c=std::sqrt(0.5*(1+v.a));
            v={c,v.b/(2*c)};
        }
    }
    Envelope(Params a,Params b):n(a.n),l(a.l),D(1u<<l),K(std::max(8u,D>>15)),m(D/K),
        C(a.bound),half_product(double(a.p)*double(b.p)*0.5),
        fixed((6.*D*double(C)*C+4.*C+2)*1.01<half_product),
        coarse((6.*D*double(C)*C+4.*C+2)*1.01/half_product){
        static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits==53);
        if(l>23||n>24*D||n<2*D||std::fegetround()!=FE_TONEAREST)
            throw std::invalid_argument("unsupported guard parameters");
        if(fixed)return;
        unsigned lo=l/2,hi=l-lo,mask=(1u<<lo)-1;
        auto x=powers(2,hi),y=powers(3,hi);
        auto u=powers(2,lo,hi),v=powers(3,lo,hi);
        weights.resize(D);
        parallel(64,[&](unsigned t){
            for(unsigned i=t*D/64;i<(t+1)*D/64;++i){
                unsigned r=(-i*n)&(D-1),s=(-2*i)&(D-1);
                weights[i]=(x[r>>lo]*u[r&mask])*(y[s>>lo]*v[s&mask]);
            }
        });
        re.resize(D/2);im.resize(D/2);
        sums.resize(m);
        angles();
    }
    static constexpr unsigned L=4;
    void fourier(unsigned q,const int32_t* digits){
        double* __restrict x=re.data()+q*m*L;
        double* __restrict y=im.data()+q*m*L;
        for(unsigned j=0;j<m;++j){
            for(unsigned t=0;t<L;++t){
                unsigned i=j*K+2*(q*L+t);
                x[j*L+t]=digits[i]*weights[i];
                y[j*L+t]=digits[i+1]*weights[i+1];
            }
        }
        // Four packed transforms per butterfly. No bit reversal is needed.
        for(unsigned h=m/2;h;h/=2){
            unsigned stride=m/(2*h);
            for(unsigned base=0;base<m;base+=2*h){
                for(unsigned j=0;j<h;++j){
                    double c=cr[j*stride],d=si[j*stride];
                    for(unsigned t=0;t<L;++t){
                        unsigned a=(base+j)*L+t,b=a+h*L;
                        double r=x[a]-x[b],s=y[a]-y[b];
                        x[a]+=x[b];y[a]+=y[b];
                        x[b]=r*c-s*d;
                        y[b]=r*d+s*c;
                    }
                }
            }
        }
        for(unsigned j=0;j<m;++j){
            double total=0.;
            for(unsigned t=0;t<L;++t){
                unsigned i=j*L+t;
                const double a=std::abs(x[i])+8192.,b=std::abs(y[i])+8192.;
                total+=a*a+b*b;
            }
            x[j]=total;
        }
    }
    double ratio(const std::vector<int32_t>& digits){
        if(fixed)return coarse;
        parallel(K/(2*L),[&](unsigned q){fourier(q,digits.data());});
        parallel(K<32?1:32,[&](unsigned t){
            unsigned size=m/(K<32?1:32);
            unsigned a=t*size,b=a+size;
            std::fill(sums.begin()+a,sums.begin()+b,0.);
            for(unsigned q=0;q<K/(2*L);++q)
                for(unsigned j=a;j<b;++j)sums[j]+=re[m*q*L+j];
        });
        double moment=0;
        for(double e:sums)moment+=e*e;
        return (moment*(double(K)/m)+4.*C+2.)*1.01/half_product;
    }
};
