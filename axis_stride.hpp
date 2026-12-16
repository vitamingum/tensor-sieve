// Mersenne-specific congruence before building the two lists.
// Read after Run in axis_collision.cpp. See AXIS_STRIDE.md.
#pragma once

// For each small prime r choose one value never attained by the integer
// exponent F(k) on a possible factor. Store it for every pair (a,B) mod r.
struct Hole {
    U r,crt;
    std::vector<U> large,small;
    static U reciprocal(U x,U r){
        for(U i=1;i<r;++i)if(x*i%r==1)return i;
        throw std::logic_error("bad wheel modulus");
    }
    Hole(U r_,U period,U m,U d,const Z& n):r(r_),large(r*r),small(r){
        crt=period/r*reciprocal(period/r%r,r);
        U T=word(((n-1)/m)%r),di=reciprocal(d,r);
        for(U i=0;i<r;++i)small[i]=(1+m*i)*reciprocal(m*d%r,r)%r;
        for(U a=0;a<r;++a)for(U b=0;b<r;++b){
            U image=0;
            for(U k=0;k<r;++k){
                U q=(1+m*k)%r;
                if(!q)continue;
                U ell=(T+r-k)*reciprocal(q,r)%r;
                U value=k*(b*ell+r-a)*di%r;
                image|=U(1)<<value;
            }
            U missing=0;
            while((image>>missing)&1)++missing;
            if(missing>=r)throw std::logic_error("full residue image");
            large[a*r+b]=missing;
        }
    }
};

struct StrideRun : Run {
    U d, w=0, density, H=0, V=0, classes=0;
    U period=1, retained=0;
    std::vector<Hole> holes;
    Mask keep;
    Z alpha; // alpha = seed^m, beta = alpha^d
    bool fallback=false;
    StrideRun(U exponent,U step,U percent):Run(exponent),d(step),density(percent){
        if(!(d==1 || d==3 || d==4 || d==12) || density<25 || density>200)
            throw std::invalid_argument("stride 1,3,4,12 and density 25..200 required");
        if(!last)return;
        while((d%4==0 && w%4) || (d%3==0 && (m*w)%3!=2))++w;
        // L = ceil((N/(d*m^3))^(1/5)), H controls the row density.
        Z x=(n-1)/(d*m*m2);
        mpz_root(x.get_mpz_t(),x.get_mpz_t(),5);
        L=word(x)+1;
        H=(density*L+99)/100;
        V=H==L?L:word(sqroot((n-1)/(Z(d*m*m2)*H*H*H)))+1;
        W=3*V;
    }
    void prepare_wheel(U modulus){
        period=modulus;
        if(period!=1 && (p<17 || !period || 5005%period))
            throw std::invalid_argument("wheel requires p >= 17 and a positive divisor of 5005");
        retained=W;
        if(period==1)return;
        for(U r:{5,7,11,13})if(period%r==0)holes.emplace_back(r,period,m,d,n);
        W+=period-1;
        retained=0;keep.resize(W);
        for(U i=0;i<W;++i){
            keep[i]=(std::gcd(i,period)==1);
            retained+=keep[i];
        }
    }
    U shift_line(const Z& a,U B,const Z& E) const{
        if(period==1)return 0;
        U sum=0;
        for(const auto& f:holes){
            U r=f.r;
            U v=f.large[mpz_fdiv_ui(a.get_mpz_t(),r)*r+B%r];
            sum+=f.crt*v;
        }
        return (sum+period-mpz_fdiv_ui(E.get_mpz_t(),period))%period;
    }
    U shift_small(U i) const{
        U sum=0;
        for(const auto& f:holes)sum+=f.crt*f.small[i%f.r];
        return sum%period;
    }
    // F(k) = k*(B*ell - a)/d. An exact hit has F(k) = E-j.
    void resolve(const Z& a,U b,const Z& v){
        Z D=b+m*a;
        Z S=b*(n+1)+m*a-m2*v;
        auto examine=[&](const Z& top,const Z& den){
            if(den==0 || top%den!=0)return;
            Z q=top/den;
            if(q>1 && q<n && n%q==0)hit(q,"exact_line");
        };
        if(D==0){examine(b*n,S);return;}
        Z discr=S*S-4*D*b*n;
        if(discr<0 || !mpz_perfect_square_p(discr.get_mpz_t()))return;
        Z r=sqroot(discr);
        examine(S+r,2*D);
        if(!composite)examine(S-r,2*D);
    }
    // Allow small k to occupy only the necessary classes modulo d.
    bool allowed(U k) const{
        if(d%4==0 && k%4 && (k+p)%4)return false;
        if(d%3==0 && (1+m*k)%3==0)return false;
        return true;
    }
    void cover_compressed(){
        for(U j=0;j<W;++j)if(period==1 || keep[j])lookup.emplace(babies[j],j);
        if(lookup.size()!=retained)throw std::logic_error("repeated compressed column");
        U span=3*V;
        U cut=std::min(last,H*V);
        Z stride=inv(power(beta,span,n),n);
        for(U r=1;r<=d;++r){
            if(!allowed(r))continue;
            ++classes;
            Z z=inv(power(alpha,r,n),n);
            for(U i=r;i<=cut;i+=d*span){
                ++small;
                U offset=shift_small(i);
                Z key=z;
                if(offset)key=(key*babies[offset])%n;
                auto it=lookup.find(key);
                if(it==lookup.end())rows.push_back(std::move(key));
                else{
                    ++full;
                    if(it->second>=offset && it->second-offset<span){
                        U k=i+(it->second-offset)*d;
                        if(k<=cut && n%(1+m*k)==0){hit(1+m*k,"exact_small");return;}
                    }
                }
                z=(z*stride)%n;
            }
        }
        Powers powbeta(n,beta,L>=1000?(2*p+7)/8:0);
        for(U first=cut+1;first<=last;){
            U J=first/H,h=first+std::min(J,last-first),c=1+m*h;
            // Approximate (N/c^2 - 1 + m*w)/(m*d), including its sign shift.
            Z shifted=n;
            if(w)shifted+=Z(m*w)*c*c;
            auto [A,B]=slope(shifted,m*d,c,J/V);
            Z a=d*A-w*B;
            // E = ceil(F(h)) + V - 1, using signed ceiling division.
            Z numerator=(B*((n-c)/m)-a*c)*h, denominator=Z(c)*d,E;
            mpz_cdiv_q(E.get_mpz_t(),numerator.get_mpz_t(),denominator.get_mpz_t());
            E+=V-1;
            E+=shift_line(a,B,E);
            Z key=powbeta(E);
            ++large;
            auto it=lookup.find(key);
            if(it==lookup.end())rows.push_back(std::move(key));
            else{
                ++full;
                resolve(a,B,d*(E-it->second));
                if(composite)return;
            }
            if(last-first<2*J+1)break;
            first+=2*J+1;
        }
    }
    void solve_compressed(U seed){
        if(!last)return;
        if(seed<2 || seed>=n)throw std::invalid_argument("base out of range");
        auto start=Clock::now();
        Z g=gcdz(n,seed);
        if(g!=1){hit(g,"base");return;}
        base=seed;
        alpha=power(seed,m,n);
        if(try_list(power(alpha,d,n))){
            // A low-order generator is inconclusive. Use the original,
            // separately tested lcm construction and the original grid.
            fallback=true;
            Run plain(p);
            plain.solve(seed);
            static_cast<Run&>(*this)=std::move(plain);
            retained=W;
            return;
        }
        if(composite)return;
        cover_compressed();
        lookup.clear(); List().swap(babies);
        auto mid=Clock::now();
        tgrid=std::chrono::duration_cast<std::chrono::nanoseconds>(mid-start).count();
        if(composite)return;
        contract(period==1?nullptr:&keep);
        tpoly=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-mid).count();
    }
};

static void stride_stream(bool wheel){
    U p,seed,d,percent,period=1;
    std::cout<<"p,seed,d,density,w,H,V,classes,width,small_rows,blocks,full,rows,cells,verdict,via,fallback,factor,grid_ns,poly_ns,total_ns";
    if(wheel)std::cout<<",period,retained";
    std::cout<<'\n';
    while(std::cin>>p>>seed>>d>>percent){
        if(wheel && !(std::cin>>period))throw std::invalid_argument("missing period");
        auto start=Clock::now();
        StrideRun t(p,d,percent);
        t.prepare_wheel(period);
        t.solve_compressed(seed);
        auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start).count();
        std::cout<<p<<','<<seed<<','<<d<<','<<percent<<','<<t.w<<','<<t.H<<','<<t.V<<','<<t.classes<<','
                 <<t.W<<','<<t.small<<','<<t.large<<','<<t.full<<','<<t.points<<','<<t.points*t.retained<<','
                 <<(t.composite?"composite":"prime")<<','<<t.via<<','<<t.fallback<<','<<t.factor<<','
                 <<t.tgrid<<','<<t.tpoly<<','<<ns;
        if(wheel)std::cout<<','<<period<<','<<t.retained;
        std::cout<<std::endl;
    }
}
