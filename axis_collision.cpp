// Exact one-coordinate decision for M_p. The only modular tests used here
// are unit checks on differences between two lists. See AXIS_COLLISION.md.
#include <gmpxx.h>
#include <algorithm>
#include <chrono>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Z=mpz_class;
using U=unsigned long;
using List=std::vector<Z>;
using Clock=std::chrono::steady_clock;
static_assert(sizeof(U)>=8,"requires 64-bit unsigned long");
static U bits(const Z& x){return mpz_sizeinbase(x.get_mpz_t(),2);}
static U word(const Z& x){
    if(!x.fits_ulong_p())throw std::overflow_error("out of word range");
    return x.get_ui();
}
static Z gcdz(const Z& a,const Z& b){
    Z g; mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t()); return g;
}
static Z inv(const Z& a,const Z& n){
    Z v;
    if(!mpz_invert(v.get_mpz_t(),a.get_mpz_t(),n.get_mpz_t()))throw std::logic_error("not a unit");
    return v;
}
static Z power(const Z& a,const Z& e,const Z& n){
    Z v;mpz_powm(v.get_mpz_t(),a.get_mpz_t(),e.get_mpz_t(),n.get_mpz_t());return v;
}
static Z sqroot(const Z& x){
    Z r;mpz_sqrt(r.get_mpz_t(),x.get_mpz_t());return r;
}
static bool prime_word(U a){
    if(a<2)return false;
    for(U d=2;d<=a/d;++d)if(a%d==0)return false;
    return true;
}

// Every strip needs a power of the same beta. Tabulate one byte per axis.
struct Powers {
    const Z& n;
    const Z& b;
    List table;
    Powers(const Z& n_,const Z& b_,U bytes):n(n_),b(b_){
        Z step=b;
        table.reserve(bytes*256);
        for(U i=0;i<bytes;++i){
            Z a=1;
            for(U j=0;j<256;++j){
                table.push_back(a);
                a=(a*step)%n;
            }
            step.swap(a);
        }
    }
    Z operator()(const Z& e) const{
        if(e<0 || bits(e)>8*(table.size()/256))return power(b,e,n);
        Z result=1;
        for(U i=0;i<mpz_size(e.get_mpz_t());++i){
            U limb=mpz_getlimbn(e.get_mpz_t(),i);
            for(U j=i*sizeof(U);limb;++j,limb>>=8)
                if(limb&255)result=(result*table[256*j+(limb&255)])%n;
        }
        return result;
    }
};
static_assert(GMP_NUMB_BITS==64,"byte window expects 64-bit GMP limbs");

// Pack at exactly enough whole limbs to keep coefficient carries separate.
static Z pack(const List& coefficients,U width){
    Z v;
    U size=width*coefficients.size();
    auto limbs=mpz_limbs_write(v.get_mpz_t(),size);
    std::fill_n(limbs,size,0);
    for(U i=0;i<coefficients.size();++i){
        const auto& x=coefficients[i];
        U len=mpz_size(x.get_mpz_t());
        if(len>width || x<0)throw std::logic_error("slot overflow");
        if(len)std::copy_n(mpz_limbs_read(x.get_mpz_t()),len,limbs+i*width);
    }
    while(size && !limbs[size-1])--size;
    mpz_limbs_finish(v.get_mpz_t(),size);
    return v;
}
using Mask=std::vector<unsigned char>;
static List convolve(const List& a,const List& b,const Z& n,U offset,U length,const Mask* keep=nullptr){
    U w=(2*bits(n)+bits(Z(std::min(a.size(),b.size())))+GMP_NUMB_BITS-1)/GMP_NUMB_BITS;
    Z c=pack(a,w)*pack(b,w);
    U end=mpz_size(c.get_mpz_t());
    auto ptr=mpz_limbs_read(c.get_mpz_t());
    List out(length);
    for(U i=0;i<length;++i){
        U pos=w*(i+offset);
        if(keep && !(*keep)[i])continue;
        if(pos>=end)break;
        auto x=out[i].get_mpz_t();
        mpz_import(x,std::min(end-pos,w),-1,sizeof(mp_limb_t),0,GMP_NAIL_BITS,ptr+pos);
        mpz_mod(x,x,n.get_mpz_t());
    }
    return out;
}
static List product(const List& roots,U start,U count,const Z& n){
    if(count<=24){
        List a(count+1);a[0]=1;
        for(U k=0;k<count;++k){
            const Z& z=roots[start+k];
            a[k+1]=1;
            for(U j=k;j>0;--j)a[j]=a[j-1]-z*a[j];
            a[0]*=-z;
        }
        for(Z& x:a)mpz_mod(x.get_mpz_t(),x.get_mpz_t(),n.get_mpz_t());
        return a;
    }
    U half=count/2;
    auto a=product(roots,start,half,n), b=product(roots,start+half,count-half,n);
    return convolve(a,b,n,0,count+1);
}
// Column j returns P(beta^j) times the unit beta^(j*(j-1)/2).
static List columns(const List& roots,const Z& beta,const Z& n,U width,const Mask* keep=nullptr){
    U r=roots.size();
    auto a=product(roots,0,r,n);
    Z inverse=inv(beta,n),step=1,t=1;
    for(Z& x:a){x=(x*t)%n;t=(t*step)%n;step=(step*inverse)%n;}
    std::reverse(a.begin(),a.end());
    List b(r+width);
    t=step=1;
    for(Z& x:b){x=t;t=(t*step)%n;step=(step*beta)%n;}
    return convolve(a,b,n,r,width,keep);
}

// A/B approximates (N/c^2-1)/m. The next denominator exceeds bound.
static std::pair<Z,U> slope(const Z& n,U m,U c,U bound){
    Z v=Z(c)*c,u=n-v;v*=m;
    Z a=1,prior=0; U b=0,prev=1;
    while(v!=0){
        Z q=u/v;
        if(b && q>(bound-prev)/b)break;
        Z rem=u-q*v;
        u.swap(v);v.swap(rem);
        Z next=q*a+prior;
        U den=b?word(q)*b+prev:1;
        prior.swap(a);a.swap(next);prev=b;b=den;
    }
    if(!b || b>bound)throw std::logic_error("bad denominator");
    return {a,b};
}
struct Run{
    U p,m,m2,L,W,last,base=0,small=0,large=0,full=0,points=0;
    Z n,R,beta,factor=0;
    bool composite=false;
    std::string via="empty";
    List babies,rows;
    std::map<Z,U> lookup;
    U tgrid=0,tpoly=0;
    explicit Run(U p_):p(p_),m(2*p),m2(m*m){
        if(p<3 || p>127 || p%2==0 || !prime_word(p))throw std::invalid_argument("odd prime exponent 3..127 required");
        n=(Z(1)<<p)-1;
        last=word((sqroot(n)-1)/m);
        R=(n+1)%m2;
        Z x=(n-1)/(m*m2);
        mpz_root(x.get_mpz_t(),x.get_mpz_t(),5);
        L=word(x)+1;
        W=3*L;
    }
    void hit(const Z& g,const std::string& where){
        if(g<=1 || g>=n || n%g!=0)throw std::logic_error("invalid factor");
        composite=true;factor=g;via=where;
    }
    // Return the exact order if less than W, or zero for a usable list.
    U try_list(const Z& candidate){
        beta=candidate;Z t=1,score=1;
        babies.clear();babies.reserve(W);
        for(U j=0;j<W;++j){
            if(j && t==1)return j;
            if(j)score=(score*(t-1))%n;
            babies.push_back(t);t=(t*beta)%n;
        }
        if(gcdz(score,n)!=1){
            for(U j=1;j<W;++j){
                Z g=gcdz(babies[j]-1,n);
                if(g>1){hit(g,"spacing");return 0;}
            }
            throw std::logic_error("lost spacing factor");
        }
        return 0;
    }
    // Combine units of small known orders into one of their lcm order.
    static Z combine(const Z& a,U da,const Z& b,U db,const Z& n){
        U x=da,y=db;
        for(U k=2;k<=std::min(x,y);++k){
            if(x%k || y%k)continue;
            U u=1,v=1;
            while(x%k==0){u*=k;x/=k;}
            while(y%k==0){v*=k;y/=k;}
            if(u>=v)x*=u;else y*=v;
        }
        if(std::gcd(x,y)!=1 || x*y!=std::lcm(da,db))throw std::logic_error("bad order split");
        return (power(a,da/x,n)*power(b,db/y,n))%n;
    }
    void make_list(U seed){
        if(seed<2 || seed>=n)throw std::invalid_argument("base out of range");
        Z g=gcdz(n,seed);
        if(g!=1){hit(g,"base");return;}
        base=seed;
        U order=try_list(power(seed,m,n));
        if(!order)return;
        // The original base is too short. Keep a generator for the lcm.
        Z acc=beta; base=0;
        if(p<23){
            for(U i=1;i<=last;++i)if(n%(1+m*i)==0){hit(1+m*i,"tiny");return;}
            via="tiny";return;
        }
        U seen=0,r=1;
        while(seen<p){
            do{++r;}while(!prime_word(r));
            ++seen;
            if(n%r==0){hit(r,"base");return;}
            Z b=power(r,m,n);
            U d=try_list(b);
            if(!d){base=r;return;}
            if(order%d!=0){
                acc=combine(acc,order,b,d,n);
                order=std::lcm(order,d);
                if(order>=W){
                    if(try_list(acc))throw std::logic_error("bad combined order");
                    return;
                }
            }
        }
        // Products of s distinct primes are all smaller than n here.
        U s=(p-1)/bits(Z(r)); Z count;
        mpz_bin_uiui(count.get_mpz_t(),p,s);
        if(count<=m*order)throw std::logic_error("insufficient order bound");
        composite=true;via="count";
    }
    void cover(){
        for(U j=0;j<W;++j)lookup.emplace(babies[j],j);
        if(lookup.size()!=W)throw std::logic_error("repeated column");
        // The small candidates are q=1+m*(i+j), j=0..W-1.
        Z stride=inv(power(beta,W,n),n),z=inv(beta,n);
        U cut=std::min(last,L*L);
        for(U i=1;i<=cut;i+=W){
            ++small;
            auto it=lookup.find(z);
            if(it==lookup.end())rows.push_back(z);
            else{
                ++full;
                U k=i+it->second;
                if(k<=cut && n%(1+m*k)==0){hit(1+m*k,"exact_small");return;}
            }
            z=(z*stride)%n;
        }
        Z C=(n+1-R)/m2;
        Powers powbeta(n,beta,L>=1000?(2*p+7)/8:0);
        for(U first=cut+1;first<=last;){
            U J=first/L,h=first+std::min(J,last-first),c=1+m*h;
            auto [A,B]=slope(n,m,c,J/L);
            Z D=B+m*A;
            Z t0=(B*(n+Z(c)*(c-R)))/(m2*Z(c))-L+1;
            Z E=B*C-A*h-t0;
            Z key=powbeta(E);
            ++large;
            auto it=lookup.find(key);
            if(it==lookup.end())rows.push_back(std::move(key));
            else{
                ++full;
                Z S=B*R+m*A*c+m2*(t0+it->second);
                Z discr=S*S-4*D*B*n;
                if(discr>=0 && mpz_perfect_square_p(discr.get_mpz_t())){
                    Z delta=sqroot(discr);
                    for(int sign:{-1,1}){
                        Z top=S+sign*delta,den=2*D;
                        if(top%den!=0)continue;
                        Z f=top/den;
                        if(f>1 && f<n && n%f==0){hit(f,"exact_line");return;}
                    }
                }
            }
            if(last-first<2*J+1)break;
            first+=2*J+1;
        }
    }
    void contract(const Mask* keep=nullptr){
        points=rows.size();
        if(!points){via="exact";return;}
        auto v=columns(rows,beta,n,W,keep);
        Z all=1;
        for(U j=0;j<W;++j)if(!keep || (*keep)[j])all=(all*v[j])%n;
        Z g=gcdz(all,n);
        if(g==1){via="unit";return;}
        if(g<n){hit(g,"grid");return;}
        for(U j=0;j<W;++j){
            if(keep && !(*keep)[j])continue;
            Z u=gcdz(v[j],n);
            if(u==1)continue;
            if(u<n){hit(u,"column");return;}
            Z point=power(beta,j,n);
            for(const Z& z:rows){
                u=gcdz(point-z,n);
                if(u!=1){hit(u,"cell");return;}
            }
            throw std::logic_error("lost collision");
        }
        throw std::logic_error("lost column");
    }
    void solve(U seed){
        if(!last)return;
        auto start=Clock::now();
        make_list(seed);
        if(composite || via=="tiny")return;
        cover();
        lookup.clear();List().swap(babies);
        auto mid=Clock::now();
        tgrid=std::chrono::duration_cast<std::chrono::nanoseconds>(mid-start).count();
        if(composite)return;
        contract();
        tpoly=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-mid).count();
    }
};
#include "axis_stride.hpp"

// Test the packed column products against individual tensor entries,
// including nonunits, repeated roots and a composite modulus.
static void selftest(){
    U tested=0;
    for(U p:{11,31,41,67,89,107,127}){
        Z n=(Z(1)<<p)-1;
        for(U base:{3,7,23}){
            if(gcdz(base,n)!=1)continue;
            Z beta=power(base,2*p,n);
            Powers window(n,beta,32);
            for(U count:{1,2,23,24,25,47,128,257}){
                U width=37;
                List roots;
                for(U i=0;i<count;++i){
                    Z e=(Z(i+1)<<p)+i*173;
                    Z a=window(e);
                    if(a!=power(beta,e,n))throw std::logic_error("window mismatch");
                    roots.push_back(i%41?a:Z(1));
                }
                auto v=columns(roots,beta,n,width);
                for(U j=0;j<width;++j){
                    Z x=power(beta,j,n),value=power(beta,j*(j?j-1:0)/2,n);
                    for(auto& z:roots)value=(value*(x-z))%n;
                    if((v[j]-value)%n!=0)throw std::logic_error("column mismatch");
                    ++tested;
                }
            }
        }
    }
    for(U a=1;a<=80;++a)for(U b=1;b<=80;++b){
        // Use elements of exact orders a and b when both divide 1008.
        if(1008%a || 1008%b)continue;
        Z c=Run::combine(power(11,1008/a,1009),a,power(11,1008/b,1009),b,1009);
        U order=1;Z x=c;
        while(x!=1 && order<=1008){x=(x*c)%1009;++order;}
        if(order!=std::lcm(a,b))throw std::logic_error("order mismatch");
    }
    // Force a saturated column on 2047. The two factors arise in
    // different rows. Neither individual cell vanishes modulo 2047.
    Run t(11);t.beta=3;t.rows={24,90};t.contract();
    if(t.via!="cell" || t.factor!=23)throw std::logic_error("saturated grid");
    std::cout<<tested<<" columns matched, order combination and split checks passed\n";
}
int main(int argc,char** argv){
    try{
        if(argc==2 && std::string(argv[1])=="check"){selftest();return 0;}
        if(argc==2 && std::string(argv[1])=="stride"){stride_stream(false);return 0;}
        if(argc==2 && std::string(argv[1])=="wheel"){stride_stream(true);return 0;}
        bool detail=argc==2 && std::string(argv[1])=="detail";
        U p,seed;
        std::cout<<"p,seed,base,L,width,small_rows,blocks,full,rows,cells,verdict,via,factor,grid_ns,poly_ns,total_ns\n";
        while(std::cin>>p>>seed){
            auto start=Clock::now();Run t(p);t.solve(seed);
            auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start).count();
            std::cout<<p<<','<<seed<<','<<t.base<<','<<t.L<<','<<t.W<<','<<t.small<<','<<t.large<<','
                     <<t.full<<','<<t.points<<','<<t.points*t.W<<','<<(t.composite?"composite":"prime")
                     <<','<<t.via<<','<<t.factor<<','<<t.tgrid<<','<<t.tpoly<<','<<ns<<std::endl;
            if(detail)std::cerr<<p<<" beta="<<t.beta<<'\n';
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
