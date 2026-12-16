// Exact search for q | (a_i b_j c_k d_l)^(2^22) + 1.
// All timings include generation of the matching keys for each q.
// The dense control reuses the very same factored keys, not one power per cell.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using U=uint64_t;
using W=__uint128_t;
using V=uint32_t;
using Clock=std::chrono::steady_clock;
using List=std::vector<U>;
constexpr unsigned N=32;
constexpr U D=1ull<<22, step=2*D;
constexpr U original=6469693230ull;
constexpr unsigned maxPairs=N*N;

static long long elapsed(Clock::time_point t){
    return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-t).count();
}
static bool prime(V x){
    for(V d=2;d<=x/d;d++)if(x%d==0)return false;
    return x>=2;
}
struct Grid{
    V a[4][N]{};
    Grid(){
        a[0][0]=266;a[1][0]=255;a[2][0]=299;a[3][0]=319;
        V p=137;
        for(unsigned i=0;i<4;i++)for(unsigned j=1;j<N;j++){
            while(!prime(p))++p;
            a[i][j]=(i==0?2:1)*p++;
        }
        if(base(0)!=original)throw std::logic_error("first cell");
    }
    U base(V ix)const{
        U v=1;
        for(int i=3;i>=0;--i){v*=a[i][ix%N];ix/=N;}
        return v;
    }
};
static List progression(unsigned bits){
    if(bits<36||bits>48)throw std::invalid_argument("sieve range");
    V limit=1u<<(bits-23),root=1u<<((bits+1)/2);
    std::vector<uint8_t> small(root+1),bad(limit+1);
    for(V p=3;p<=root;p+=2)if(!small[p]){
        if(p<=root/p)for(V i=p*p;i<=root;i+=2*p)small[i]=1;
        // q=1+2^23 u. Start at u=-2^(-23) modulo p.
        V u=p-1;
        for(int j=0;j<23;j++)u=(u+(u%2)*p)>>1;
        // Never strike q=p itself, including when root > 2^23.
        if(step*u+1==p)u+=p;
        for(V j=u;j<=limit;j+=p)bad[j]=1;
    }
    List qs;
    for(V j=1;j<=limit;j++)if(!bad[j])qs.push_back(step*j+1);
    return qs;
}
struct Mont{
    U q,inv,one;
    explicit Mont(U q):q(q){
        U t=q-1;
        inv=1-t+t*t;
        one=(W(1)<<64)%q;
        if(q*inv!=1)throw std::logic_error("Montgomery inverse");
    }
    U mul(U a,U b)const{
        W x=W(a)*b;
        U hi=U(x>>64),sub=U(W(U(x)*inv)*q>>64);
        return hi>=sub?hi-sub:hi+q-sub;
    }
    U power(U x,U e)const{
        U r=one;
        for(;e;e>>=1){
            if(e&1)r=mul(r,x);
            x=mul(x,x);
        }
        return r;
    }
    U lift(U a)const{
        U x=U((W(a)<<64)%q);
        for(int j=0;j<22;j++)x=mul(x,x);
        return x;
    }
};
struct Keys{
    std::array<U,maxPairs> left,right;
    V id[maxPairs];
    V len;
    void build(const Grid&g,const Mont&M,V n){
        U t[4][N],pre[2*N];
        U prod=M.one;
        for(V axis=0;axis<4;axis++)for(V j=0;j<n;j++){
            U v=M.lift(g.a[axis][j]);
            t[axis][j]=v;
            if(axis>=2){
                pre[(axis-2)*n+j]=prod;
                prod=M.mul(prod,v);
            }
        }
        // One inversion for all 2n values, in Montgomery representation.
        U inv=M.power(prod,M.q-2);
        for(V r=2*n;r-->0;){
            U&v=t[2+r/n][r%n];
            U w=M.mul(inv,pre[r]);
            inv=M.mul(inv,v);
            v=w;
        }
        if(inv!=M.one)throw std::logic_error("inversion");
        for(V i=0;i<n;i++)for(V j=0;j<n;j++){
            V k=i*n+j;
            left[k]=M.mul(t[0][i],t[1][j]);
            right[k]=M.q-M.mul(t[2][i],t[3][j]);
            id[k]=i*N+j;
        }
        len=n*n;
    }
};
enum Mode {dense,sorting,join,direct};
static const char* names[]={"dense","sort","join","direct"};
struct Hit{
    V ix;U q;
    bool operator==(const Hit&b)const{return q==b.q&&ix==b.ix;}
    bool operator<(const Hit&b)const{return q==b.q?ix<b.ix:q<b.q;}
};
using Hits=std::vector<Hit>;
static Hits run(const Grid&g,const List&qs,V n,Mode method){
    Keys K;
    Hits hits;
    std::array<int,4*maxPairs> head;
    std::array<int,maxPairs> next;
    std::array<std::pair<U,V>,maxPairs> order;
    for(U q:qs){
        Mont M(q);
        if(method==direct){
            for(V i=0;i<n;i++)for(V j=0;j<n;j++)
            for(V k=0;k<n;k++)for(V l=0;l<n;l++){
                V ix=((i*N+j)*N+k)*N+l;
                if(M.lift(g.base(ix)%q)==q-M.one)hits.push_back({ix,q});
            }
            continue;
        }
        K.build(g,M,n);
        const V len=K.len;
        auto emit=[&](V i,V j){hits.push_back({K.id[i]*N*N+K.id[j],q});};
        if(method==dense){
            for(V i=0;i<len;i++)
                for(V j=0;j<len;j++)
                    if(K.left[i]==K.right[j])emit(i,j);
        }else if(method==sorting){
            for(V i=0;i<len;i++)order[i]={K.left[i],i};
            std::sort(order.begin(),order.begin()+len);
            for(V j=0;j<len;j++){
                auto end=order.begin()+len;
                auto it=std::lower_bound(order.begin(),end,std::make_pair(K.right[j],V(0)));
                while(it!=end&&it->first==K.right[j]){emit(it->second,j);++it;}
            }
        }else{
            V mask=4*len-1;
            auto bucket=[&](U x){return V(((x^(x>>27))*0x9e3779b97f4a7c15ull)>>32)&mask;};
            std::fill_n(head.begin(),4*len,-1);
            for(V i=0;i<len;i++){
                V b=bucket(K.left[i]);
                next[i]=head[b];head[b]=int(i);
            }
            for(V j=0;j<len;j++)
                for(int i=head[bucket(K.right[j])];i!=-1;i=next[i])
                    if(K.left[i]==K.right[j])emit(V(i),j);
        }
    }
    return hits;
}
static void bench(const Grid&g,const List&qs){
    List subset;
    for(size_t j=0;j<512;j++)subset.push_back(qs[j*qs.size()/512]);
    std::cout<<"side,cells,primes,rep,method,hits,ns\n";
    for(V n:{4u,8u,16u,32u}){
        Hits gold=run(g,subset,n,join);
        std::sort(gold.begin(),gold.end());
        for(V rep=0;rep<6;rep++)for(V i=0;i<3;i++){
            Mode mode=Mode((i+rep)%3);
            auto t=Clock::now();Hits h=run(g,subset,n,mode);auto cost=elapsed(t);
            std::sort(h.begin(),h.end());
            if(h!=gold)throw std::logic_error("benchmark mismatch");
            std::cout<<n<<','<<n*n*n*n<<','<<subset.size()<<','<<rep<<','<<names[mode]<<','<<h.size()<<','<<cost<<std::endl;
        }
        // Independent per-base powering on the first eight sampled primes.
        List sub(subset.begin(),subset.begin()+8);
        Hits control=run(g,sub,n,join);
        std::sort(control.begin(),control.end());
        for(V rep=0;rep<2;rep++)for(V i=0;i<2;i++){
            Mode mode=(i+rep)%2?direct:join;
            auto t=Clock::now();Hits h=run(g,sub,n,mode);auto cost=elapsed(t);
            std::sort(h.begin(),h.end());
            if(h!=control)throw std::logic_error("direct mismatch");
            std::cout<<n<<','<<n*n*n*n<<','<<sub.size()<<','<<rep<<','<<names[mode]<<','<<h.size()<<','<<cost<<std::endl;
        }
    }
}
int main(int argc,char**argv){
    if(argc<2)return 2;
    std::string command=argv[1];
    Grid g;
    auto t=Clock::now();
    List qs=progression(argc==3?std::stoul(argv[2]):44);
    auto setup=elapsed(t);
    if(command=="bench"){bench(g,qs);return 0;}
    if(command!="screen"&&command!="scan"&&command!="sorted")return 2;
    Mode mode=command=="scan"?dense:command=="sorted"?sorting:join;
    t=Clock::now();
    Hits hits=run(g,qs,N,mode);
    auto cost=elapsed(t);
    t=Clock::now();
    std::vector<U> least(N*N*N*N);
    for(auto x:hits)if(!least[x.ix])least[x.ix]=x.q;
    U count=0;
    std::cout<<"index,base,least_factor\n";
    for(V j=0;j<least.size();j++)if(least[j]){
        ++count;
        std::cout<<j<<','<<g.base(j)<<','<<least[j]<<'\n';
    }
    std::cout.flush();
    std::cerr<<"primes,hits,composites,unknown,first_factor,setup_ns,screen_ns,export_ns\n"
      <<qs.size()<<','<<hits.size()<<','<<count<<','<<least.size()-count<<','<<least[0]<<','
      <<setup<<','<<cost<<','<<elapsed(t)<<std::endl;
}
