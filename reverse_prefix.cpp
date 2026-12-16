// Exact parity of all primes in an interval. No table of primes is supplied.
// Truncated unordered product tensor -> primitive pairs -> remove powers.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using U=std::uint64_t;
using W=__uint128_t;
using Clock=std::chrono::steady_clock;
static constexpr U maxN=(U(1)<<62)-1;
static U root(U n){
    U a=std::sqrt((double)n);
    while((a+1)*(a+1)<=n)++a;
    while(a*a>n)--a;
    return a;
}
static U cube(U n){
    U a=std::cbrt((double)n);
    while(W(a+1)*(a+1)*(a+1)<=n)++a;
    while(W(a)*a*a>n)--a;
    return a;
}
static bool fits(U r,U k,U n){
    W a=1;
    while(k--){a*=r;if(a>n)return false;}
    return true;
}
static U iroot(U n,U k){
    if(k==2)return root(n);
    if(k==3)return cube(n);
    U a=std::pow((double)n,1./k);
    while(fits(a+1,k,n))++a;
    while(!fits(a,k,n))--a;
    return a;
}
static U linear_sum(U len,U d,U a,U b){
    // Sum floor((a*i+b)/d) over 0<=i<len. All arguments nonnegative.
    U z=0;
    for(;;){
        if(a>=d){z+=len*(len-1)/2*(a/d);a%=d;}
        if(b>=d){z+=len*(b/d);b%=d;}
        U y=a*len+b;
        if(y<d)return z;
        len=y/d;b=y%d;std::swap(a,d);
    }
}
struct Work {U direct=0,blocks=0,pieces=0,queries=0;};
static W elementary(U x){
    U r=root(x); W z=0;
    for(U i=1;i<=r;i++)z+=x/i-i;
    return z;
}
static W unordered_pairs(U x,Work& work,U cut=48){
    // B(x) counts all a<b, ab<=x. Exact return, including the leading units.
    U r=root(x),C=cube(x)+1,stop=std::min(r,cut*C);
    W z=0;
    for(U i=1;i<=stop;i++)z+=x/i;
    work.direct+=stop;
    for(U c=stop+1;c<=r;){
        U L=std::min(c/C,r-c+1);
        ++work.blocks;
        // a/b approximates x/c^2. Last convergent with denominator <= L.
        U h=x,k=c*c,ap=0,a=1,bp=1,b=0;
        while(k){
            U t=h/k;
            if(b && t>(L-bp)/b)break;
            U rem=h%k;h=k;k=rem;
            U a2=t*a+ap,b2=t*b+bp;
            ap=a;a=a2;bp=b;b=b2;
        }
        W num=W(x)*b;
        // (T(j)-a*j)/b has the same floor as x/(c+j).
        auto T=[&](U j)->U{return U(num/(c+j))+a*j;};
        // The first differences of b*x/(c+j)+a*j are increasing.
        U split=0;
        if(a==0||W(a)*(c+L-1)*(c+L)<=num)split=L;
        else if(W(a)*c*(c+1)<num){
            U lo=0,hi=L-1;
            while(hi-lo>1){
                U mid=(lo+hi)/2;
                if(W(a)*(c+mid)*(c+mid+1)<num)lo=mid;else hi=mid;
            }
            split=hi;
        }
        for(U j=0;j<L;){
            U end=(j<split?split:L),v=T(j);
            if(T(end-1)!=v){
                U lo=j,hi=end-1;
                while(hi-lo>1){
                    U mid=(lo+hi)/2;
                    if(T(mid)==v)lo=mid;else hi=mid;
                }
                end=hi;
            }
            // Reverse this run to use a nonnegative slope.
            z+=linear_sum(end-j,b,a,v-a*(end-1));
            ++work.pieces;
            j=end;
        }
        c+=L;
    }
    return z-W(r)*(r+1)/2;
}
static std::string decimal(W n){
    std::string s;
    do{s+=char('0'+n%10);n/=10;}while(n);
    std::reverse(s.begin(),s.end());return s;
}
struct Sieve {
    std::vector<unsigned char> small;
    std::unordered_map<U,bool> pow_cache,pi_cache;
    U y;
    Work work;
    explicit Sieve(U n,U custom=0){
        // An approximate cutoff is sufficient. Arithmetic and all roots are exact.
        y=custom?custom:std::min<U>(n,std::max<U>(64,U(std::pow(double(n),3./7))));
        small.resize(y+1);
        for(U a=1;a*(a+1)<=y;a++)
            for(U t=a*(a+1);t<=y;t+=a)small[t]^=1;
        // Apply each square dilation to the same current vector in reverse
        // order of its source indices, so freshly painted bits are never read.
        for(U e=2;e<63&&(U(1)<<e)<=y/2;e*=2){
            for(U t=y/(U(1)<<e);t>=2;--t)if(small[t]){
                U lim=y/t;
                for(U d=2;;++d){
                    W u=d;
                    for(U k=1;k<e&&u<=lim;k*=2)u*=u;
                    if(u>lim)break;
                    small[t*U(u)]^=1;
                }
            }
        }
        for(U i=1;i<=y;i++)small[i]^=small[i-1];
    }
    bool powers(U x){
        if(x<=y)return small[x];
        auto found=pow_cache.find(x);
        if(found!=pow_cache.end())return found->second;
        bool bit=bool(unordered_pairs(x,work)&1);
        U c=cube(x);
        for(U i=2;i<=c;i++)bit^=powers(x/(i*i));
        // Group all larger square divisors by the common quotient.
        U d=c+1;
        while(d*d<=x/2){
            U v=x/(d*d),last=root(x/v);
            if((last-d)%2==0)bit^=powers(v);
            d=last+1;
        }
        pow_cache.emplace(x,bit);
        return bit;
    }
    bool primes(U x){
        if(x<2)return false;
        auto found=pi_cache.find(x);
        if(found!=pi_cache.end())return found->second;
        ++work.queries;
        bool bit=powers(x);
        for(U k=2;k<63&&(U(1)<<k)<=x;++k)bit^=primes(iroot(x,k));
        pi_cache.emplace(x,bit);
        return bit;
    }
};
static void check(){
    constexpr U limit=200000;
    std::vector<bool> prime(limit+1,true);
    prime[0]=prime[1]=false;
    for(U p=2;p*p<=limit;p++)if(prime[p])
        for(U a=p*p;a<=limit;a+=p)prime[a]=false;
    Sieve s(limit,67),whole(limit,limit);
    Work work;
    bool parity=false;
    for(U n=1;n<=limit;n++){
        parity^=prime[n];
        if(s.primes(n)!=parity||whole.primes(n)!=parity)throw std::runtime_error("prefix "+std::to_string(n));
        if(n<=3000||n%41==0){
            if(unordered_pairs(n,work,1)!=elementary(n))throw std::runtime_error("block "+std::to_string(n));
        }
    }
    U state=4949;
    for(U i=0;i<120;i++){
        state=state*6364136223846793005ULL+1;
        U n=1+state%1000000000000ULL;
        if(unordered_pairs(n,work,1)!=elementary(n))throw std::runtime_error("random block");
    }
    std::cout<<"ok "<<limit<<" prefixes and 120 additional product sums\n";
}
static void solve(U lo,U hi){
    if(lo>hi||lo<2||hi>maxN)throw std::invalid_argument("range");
    auto t0=Clock::now();
    Sieve s(hi);
    auto t1=Clock::now();
    U l=lo,h=hi,queries=2;
    bool below=s.primes(l-1),top=s.primes(h),odd=below!=top;
    auto t2=Clock::now();
    if(odd)while(l<h){
        U m=l+(h-l)/2;
        bool mid=s.primes(m);
        ++queries;
        if(mid!=below)h=m;
        else{l=m+1;below=mid;}
    }
    auto now=Clock::now();
    auto ns=[](auto a,auto b){return std::chrono::duration_cast<std::chrono::nanoseconds>(b-a).count();};
    std::cout<<lo<<','<<hi<<','<<odd<<','<<(odd?l:0)<<','<<queries<<','<<s.y<<','
             <<s.pow_cache.size()<<','<<s.work.queries<<','<<s.work.direct<<','<<s.work.blocks<<','
             <<s.work.pieces<<','<<ns(t0,t1)<<','<<ns(t1,t2)<<','<<ns(t0,now)<<std::endl;
}
int main(int argc,char** argv){
    try{
        if(argc>1&&std::string(argv[1])=="check"){check();return 0;}
        if(argc>1&&std::string(argv[1])=="rank"){
            U n;
            std::cout<<"n,Bprev,B,rank,direct,blocks,pieces,ns\n";
            while(std::cin>>n){
                if(n<2||n>maxN)throw std::invalid_argument("n");
                Work w;
                auto t=Clock::now();
                W a=unordered_pairs(n-1,w),b=unordered_pairs(n,w);
                U r=root(n);
                U rank=2*U(b-a)+(r*r==n)-2;
                auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-t).count();
                std::cout<<n<<','<<decimal(a)<<','<<decimal(b)<<','<<rank<<','<<w.direct<<','<<w.blocks<<','<<w.pieces<<','<<ns<<std::endl;
            }
            return 0;
        }
        U lo,hi;
        std::cout<<"lo,hi,odd,prime_or_zero,queries,base_limit,power_states,prefix_states,direct,blocks,pieces,setup_ns,parity_ns,total_ns\n";
        while(std::cin>>lo>>hi)solve(lo,hi);
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
