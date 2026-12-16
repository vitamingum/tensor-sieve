// Exact small-cohort timing. No input files and no supplied factors.
#include <gmpxx.h>
#include <array>
#include <chrono>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <vector>

using Z = mpz_class;
using Clock = std::chrono::steady_clock;

struct Ring {
    unsigned p;
    Z n, hi, temp;
    explicit Ring(unsigned p) : p{p}, n{(Z(1)<<p)-1} {}

    // Fold a product of two canonical residues. Allow a subsequent subtraction
    // of one canonical residue, used in the trace recurrence.
    void mul(Z &out, const Z &a, const Z &b, const Z &subtract) {
        temp = a*b;
        mpz_fdiv_q_2exp(hi.get_mpz_t(),temp.get_mpz_t(),p);
        mpz_fdiv_r_2exp(temp.get_mpz_t(),temp.get_mpz_t(),p);
        temp += hi;
        temp -= subtract;
        if (temp >= n) temp -= n;
        else if (temp < 0) temp += n;
        out.swap(temp);
    }

    Z divisor(const Z &x) const {
        Z g=gcd(x,n);
        return g>1 && g<n ? g : Z(0);
    }

    Z extra_power(const Z &x, unsigned exponent) {
        Z y=x, zero=0;
        for (unsigned mask=(1u<<(31-__builtin_clz(exponent)))>>1; mask; mask>>=1) {
            mul(y,y,y,zero);
            if (exponent&mask) mul(y,y,x,zero);
        }
        return y;
    }

    Z trace(const Z &a, unsigned long exponent) {
        Z v=2, w=a, z, two=2;
        for (unsigned long j=1UL << (63-__builtin_clzl(exponent)); j; j>>=1) {
            mul(z,v,w,a);
            if (exponent & j) {
                mul(w,w,w,two);
                v.swap(z);
            } else {
                mul(v,v,v,two);
                w.swap(z);
            }
        }
        return v;
    }

    bool test(bool ll) {
        Z s=ll?4:3, sub=ll?2:0;
        for (unsigned j=0; j<p-2*ll; ++j) mul(s,s,s,sub);
        return s == (ll?0:9);
    }
};

struct Pairs {
    Ring &r;
    Z step, old, now, zero;
    std::array<Z,4> baby;

    Pairs(Ring &r, const Z &v):r(r),step(r.trace(v,30)),old(2),now(step),zero(0) {
        Z a=2, b=v, c;
        for (int j=1,k=0;j<=13;++j) {
            if (std::gcd(j,30)==1) baby[k++]=b;
            r.mul(c,v,b,a);
            a.swap(b); b.swap(c);
        }
    }

    Z probe(unsigned rows) {
        Z g=1,t;
        std::vector<Z> giants;
        giants.reserve(rows);
        for (unsigned i=0; i<rows; ++i) {
            giants.push_back(now);
            for (const auto &b: baby) {
                t=now-b;
                if(t<0) t+=r.n;
                r.mul(g,g,t,zero);
            }
            r.mul(t,now,step,old);
            old.swap(now); now.swap(t);
        }
        if (g!=0) return r.divisor(g);
        for (const auto &a:giants) for (const auto &b:baby) {
            g=r.divisor(a-b);
            if (g!=0) return g;
        }
        return 0;
    }
};

Z trial(unsigned p) {
    for (unsigned q=2*p+1; q<=65536; q+=2*p) {
        if (q%8!=1 && q%8!=7) continue;
        unsigned long x=1,y=2;
        for (unsigned k=p; k; k>>=1) {
            if (k&1) x=x*y%q;
            y=y*y%q;
        }
        if (x==1) return Z(q);
    }
    return 0;
}

template<class F> long long timed(F f) {
    auto t=Clock::now();
    f();
    return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-t).count();
}

Z grid_from(Ring &r,const Z &x,unsigned rows) {
    Z inv;
    if (!mpz_invert(inv.get_mpz_t(),x.get_mpz_t(),r.n.get_mpz_t()))
        throw std::logic_error("Expected a unit");
    return Pairs(r,(x+inv)%r.n).probe(rows);
}

// Compare full alternatives starting after the common stage 1. Rotate order.
void power_trial(Ring &r,const Z &x) {
    std::array<Z,4> hits;
    std::array<long long,4> costs;
    for(unsigned j=0;j<4;j++){
        unsigned k=(j+r.p/2)%4;
        costs[k]=timed([&] {
            if(k==0) hits[k]=grid_from(r,x,16);
            else {
                Z y=r.extra_power(x,900);
                hits[k]=r.divisor(y-1);
                if(k>1 && hits[k]==0) hits[k]=grid_from(r,y,k==2?16:48);
            }
        });
    }
    bool pass=false;
    auto elapsed=timed([&] {pass=r.test(false);});
    if(pass && !r.test(true)) throw std::logic_error("PRP pseudoprime");
    std::cout<<r.p;
    for(unsigned k=0;k<4;k++) {
        if(hits[k]!=0 && (r.n%hits[k]!=0 || pass))
            throw std::logic_error("Invalid factor");
        std::cout<<','<<hits[k]<<','<<costs[k];
    }
    std::cout<<','<<elapsed<<','<<pass<<'\n';
}

// Fresh interval, after common filters. Charge for each add-on separately.
// No timing assumptions about how much a skipped PRP would save here.
void held_out(Ring &r,const Z &x,unsigned long e,Pairs &base) {
    std::array<Z,4> hits;
    std::array<long long,4> costs;
    for(unsigned j=0;j<4;j++){
        unsigned k=(j+r.p/2)%4;
        costs[k]=timed([&] {
            if(k==0) {
                Z t=r.trace(4,e);
                hits[k]=r.divisor(t-2);
                if(hits[k]==0) hits[k]=Pairs(r,t).probe(16);
            } else if(k==1) hits[k]=base.probe(32);
            else hits[k]=r.divisor(r.extra_power(x,k==2?30:900)-1);
        });
    }
    std::cout<<r.p;
    for(unsigned k=0;k<4;k++) {
        if(hits[k]!=0 && r.n%hits[k]!=0) throw std::logic_error("Invalid factor");
        std::cout<<','<<hits[k]<<','<<costs[k];
    }
    std::cout<<'\n';
}

int main(int argc, char **argv) {
    bool powers=argc==2 && std::string_view(argv[1])=="--powers";
    bool hold=argc==2 && std::string_view(argv[1])=="--holdout";
    if(argc!=1 && !powers && !hold)
        throw std::invalid_argument("usage: blind [--powers|--holdout]");
    unsigned long L=1;
    for (unsigned long j=2;j<=31;++j) L=std::lcm(L,j);
    if(hold) std::cout<<"p,trace,trace_ns,wide,wide_ns,x30,x30_ns,x900,x900_ns\n";
    else if(powers) std::cout<<"p,base,base_ns,power,power_ns,grid,grid_ns,long,long_ns,prp_ns,prp_pass\n";
    else std::cout << "p,baseline,factor,trace4,wide,trace_ns,wide_ns,prp_ns,prp_pass\n";
    for(unsigned p=hold?16385:4097; p<=(hold?32768:16384); p+=2) {
        bool prime=true;
        for (unsigned d=3;d*d<=p;d+=2) if (p%d==0) {prime=false; break;}
        if (!prime) continue;
        Ring r(p);
        auto e=2*p*L;
        Z x=3, inv, g=trial(p);
        const char *status="tf";
        if (g==0) {
            status="p1";
            mpz_powm_ui(x.get_mpz_t(),x.get_mpz_t(),e,r.n.get_mpz_t());
            g=r.divisor(x-1);
        }
        if (g!=0) {
            if(powers || hold) continue;
            std::cout << p << ',' << status << ',' << g << ",,,,,,\n";
            continue;
        }
        if(powers) {
            power_trial(r,x);
            continue;
        }
        // Convert the base-3 element to a trace, giving the same paired
        // grid on both sides. Over a field equality tests order | 30k +/- j.
        if (!mpz_invert(inv.get_mpz_t(),x.get_mpz_t(),r.n.get_mpz_t()))
            throw std::logic_error("3 is a unit for odd p");
        Pairs base(r,(x+inv)%r.n);
        if ((g=base.probe(16))!=0) {
            if(hold) continue;
            std::cout << p << ",p2," << g << ",,,,,,\n";
            continue;
        }
        if(hold) {
            held_out(r,x,e,base);
            continue;
        }
        Z a,b;
        long long ta=0,tb=0;
        for(int i=0;i<2;i++) {
            if (((p>>1)+i)%2) ta=timed([&] {
                Z t=r.trace(4,e);
                a=r.divisor(t-2);
                if (a==0) a=Pairs(r,t).probe(16);
            });
            else tb=timed([&] { b=base.probe(32); });
        }
        bool passed=false;
        auto tp=timed([&] {passed=r.test(false);});
        if (passed && !r.test(true)) throw std::logic_error("PRP pseudoprime");
        if ((a!=0 && r.n%a!=0) || (b!=0 && r.n%b!=0) || (passed && (a!=0 || b!=0)))
            throw std::logic_error("Invalid factor");
        std::cout << p << ",survived,0," << a << ',' << b << ',' << ta << ',' << tb
                  << ',' << tp << ',' << passed << '\n';
    }
}
