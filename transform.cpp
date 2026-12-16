// Compare one-step and fused Lucas-Lehmer compositions on the same CPU.
// The FFT is experimental. The reference is always the exact integer calculation.
#include <Accelerate/Accelerate.h>
#include <gmpxx.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <vector>

using Z = mpz_class;
using Clock = std::chrono::steady_clock;

struct Fold {
    unsigned p;
    Z n, x, t, hi;
    Fold(unsigned bits, const Z &start):p(bits),n((Z(1)<<bits)-1),x(start){}
    void step(){
        t=x*x;
        mpz_fdiv_q_2exp(hi.get_mpz_t(), t.get_mpz_t(),p);
        mpz_fdiv_r_2exp(x.get_mpz_t(), t.get_mpz_t(),p);
        x+=hi;
        x-=2;
        if(x<0) x+=n;
        else if(x>=n) x-=n;
    }
};

template<bool center> struct DWT {
    const unsigned p, logn, n;
    std::vector<double> re, im, weight, scale;
    std::vector<unsigned> width;
    FFTSetupD setup;
    double peak=0;
    DWT(unsigned p, unsigned lg):p(p),logn(lg),n(1U<<lg),
        re(n/2),im(n/2),weight(n),scale(n),width(n),
        setup(vDSP_create_fftsetupD(logn,kFFTRadix2)) {
        if (!setup || n>p || (p+n-1)/n>24) throw std::runtime_error("bad transform size");
        for(unsigned j=0;j<n;j++) {
            unsigned long offset=(1UL*j*p+n-1)/n;
            width[j]=(1UL*(j+1)*p+n-1)/n-offset;
            weight[j]=std::exp2(double(offset*n-1UL*j*p)/n);
            scale[j]=1.0/(n*weight[j]);
        }
    }
    ~DWT(){vDSP_destroy_fftsetupD(setup);}
    DWT(const DWT&)=delete;
    DWT& operator=(const DWT&)=delete;

    double &at(unsigned j) {return j%2 ? im[j/2] : re[j/2];}
    void emit(unsigned j, int64_t v, int64_t &carry) {
        const auto bits=width[j];
        const int64_t radix=1LL<<bits;
        v+=carry;
        carry=(v+radix/2)>>bits;
        // Both endpoints represent the same digit if the carry is adjusted.
        // Rounding to the nearest even quotient avoids a fixed negative bias.
        if constexpr(center) carry-=((v-carry*radix==-radix/2) && (carry&1));
        at(j)=double(v-carry*radix)*weight[j];
    }
    void wrap(int64_t carry) {
        for(unsigned k=0;carry;k++) {
            if(k>=3*n) throw std::runtime_error("carry loop");
            unsigned j=k&(n-1);
            emit(j,std::llround(at(j)/weight[j]),carry);
        }
    }
    void load(const Z &x) {
        int64_t carry=0;
        for(unsigned j=0,b=0;j<n;j++) {
            int64_t word=0;
            for(unsigned i=0;i<width[j];i++,b++)
                word+=int64_t(mpz_tstbit(x.get_mpz_t(),b))<<i;
            emit(j,word,carry);
        }
        wrap(carry);
        peak=0;
    }
    Z residue(){
        // Pack the signed digits with a final signed carry at position p.
        // Keep memory linear in bits even at 16 million digits.
        std::vector<uint64_t> v((p+63)/64+1);
        long carry=0;
        for(unsigned j=0,b=0;j<n;j++){
            long t=std::llround(at(j)/weight[j])+carry;
            carry=t>>width[j];
            uint64_t word=t-carry*(1L<<width[j]);
            v[b/64]|=word<<(b%64);
            if(b%64+width[j]>64) v[b/64+1]|=word>>(64-b%64);
            b+=width[j];
        }
        Z result;
        mpz_import(result.get_mpz_t(),v.size(),-1,sizeof(uint64_t),0,0,v.data());
        const Z mod=(Z(1)<<p)-1;
        return (result+carry+mod)%mod;
    }

    // Each polynomial step is z -> z^2 - 2. In --late the final -2
    // enters as an exact integer carry. The historical early mode can
    // silently fail at large sizes, so ALWAYS compare against the reference.
    bool block(unsigned count, bool late=false) {
        DSPDoubleSplitComplex z{re.data(),im.data()};
        vDSP_fft_zripD(setup,&z,1,logn,FFT_FORWARD);
        for(unsigned k=0;k<count;k++) {
            double h=(k==0?0.5:1.0); // real forward FFT returns twice the DFT
            double dc=re[0]*h,ny=im[0]*h;
            const double sub=(late && k+1==count)?0.0:2.0;
            re[0]=dc*dc-sub;
            im[0]=ny*ny-sub;
            for(unsigned i=1;i<n/2;++i) {
                double a=re[i]*h,b=im[i]*h;
                re[i]=(a*a-b*b)-sub;
                im[i]=2*a*b;
            }
        }
        vDSP_fft_zripD(setup,&z,1,logn,FFT_INVERSE);
        int64_t carry=late?-2:0;
        for(unsigned j=0;j<n;j++) {
            const double v=at(j)*scale[j];
            if(!(std::abs(v)<0x1p52)) return false;
            const double t=std::nearbyint(v);
            peak=std::max(peak,std::abs(t-v));
            emit(j,int64_t(t),carry);
        }
        wrap(carry);
        // A small fractional part alone cannot prove correctness.
        return peak<0.25;
    }
};

template<class F> long long ns(F f) {
    auto start=Clock::now();
    f();
    return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start).count();
}

template<bool center>
void trial(unsigned p, unsigned count, unsigned lg, unsigned batch, const Z &start, unsigned repeat, bool full, bool late=false){
    Fold exact(p,start);
    DWT<center> fft(p,lg);
    fft.load(start);
    if(fft.residue()!=start) throw std::runtime_error("digit round trip failed");
    bool ok=true;
    long long ref=0, test=0;
    for(unsigned pass=0;pass<2;pass++) {
        if ((pass+repeat)%2==0) ref=ns([&]{
            for(unsigned i=0;i<count;i++) exact.step();
        });
        else test=ns([&]{
            for(unsigned i=0;i<count && ok;i+=batch) ok=fft.block(std::min(batch,count-i),late);
        });
    }
    if(full && (exact.x==0) != (p==521 || p==1279 || p==19937))
        throw std::runtime_error("unexpected LL answer");
    const bool match=ok && fft.residue()==exact.x;
    std::cout<<p<<','<<count<<','<<full<<','<<repeat<<','<<fft.n<<','<<batch<<','
             <<ref<<','<<test<<','<<fft.peak<<','<<(ok?(match?"match":"mismatch"):"guard")<<'\n';
}

int main(int argc, char **argv){
    bool center=argc==2 && std::string_view(argv[1])=="--center";
    bool late=argc==2 && std::string_view(argv[1])=="--late";
    bool diagnose=argc==2 && std::string_view(argv[1])=="--diagnose";
    bool large=late || diagnose || (argc==2 && std::string_view(argv[1])=="--early");
    if(argc!=1 && !center && !large)
        throw std::invalid_argument("usage: transform [--center|--early|--late|--diagnose]");
    gmp_randclass rng(gmp_randinit_mt);
    rng.seed(314159UL);
    if(diagnose) {
        const unsigned p=150000001;
        std::cout<<"repeat,early_minus_exact,late_minus_exact\n";
        DWT<false> fft(p,23);
        for(unsigned rep=0;rep<4;rep++) {
            Z start=rng.get_z_range((Z(1)<<p)-1);
            Fold exact(p,start);
            exact.step();
            std::cout<<rep;
            for(bool subtract_late:{false,true}) {
                fft.load(start);
                if(!fft.block(1,subtract_late)) throw std::runtime_error("guard");
                Z delta=fft.residue()-exact.x;
                if(!mpz_fits_slong_p(delta.get_mpz_t()))
                    throw std::runtime_error("large discrepancy");
                std::cout<<','<<delta;
            }
            std::cout<<'\n';
        }
        return 0;
    }
    std::cout<<"p,steps,full,repeat,words,batch,fold_ns,fft_ns,peak,status\n";
    if(large) {
        const unsigned p=150000001;
        for(unsigned rep=0;rep<4;rep++) {
            Z start=rng.get_z_range((Z(1)<<p)-1);
            for(unsigned i=0;i<2;i++) {
                trial<false>(p,4,23+(i^unsigned(rep%2)),1,start,rep,false,late);
                std::cout.flush();
            }
        }
        return 0;
    }
    for(unsigned p : {521u,1279u,19937u,19949u,65537u,131071u,262147u,524287u,1048573u,2097143u,4194301u}){
        bool full=p<20000;
        unsigned count=full?p-2:(p<=262147?128:32);
        for(unsigned rep=0;rep<4;rep++){
            Z start=full?Z(4):Z(rng.get_z_range((Z(1)<<p)-1));
            for(unsigned batch : {1u,2u,3u}) {
                if(batch==3 && p>1279) continue;
                unsigned lg=4;
                unsigned budget=batch==1?16:(batch==2?5:2);
                while((1U<<lg)*budget<p) ++lg;
                if((1U<<lg)>p) continue;
                if(center) trial<true>(p,count,lg,batch,start,rep,full);
                else trial<false>(p,count,lg,batch,start,rep,full);
            }
        }
    }
}
