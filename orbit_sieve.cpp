// Common-seed progression: n = n0+30*i, 0<=i<B^2.
// Benchmark a scalar walk and exact baby-step giant-step joins. No large residues.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using Clock=std::chrono::steady_clock;
using U=uint64_t;
using V=uint32_t;
constexpr U n0=136279843, step=30;
constexpr V B=256,N=B*B,H=4*B;
static V power(V x,U n,V p){
    U z=1;
    for(;n;n>>=1){
        if(n&1)z=z*x%p;
        x=U(x)*x%p;
    }
    return z;
}
struct Mul{
    V p,y,approx;
    Mul(V p,V y):p(p),y(y),approx((U(y)<<32)/p){}
    V operator()(V a)const{
        V q=(U(a)*approx)>>32;
        V r=a*y-q*p;
        return r>=p?r-p:r;
    }
};
struct Output{
    std::vector<V> least;
    U hits=0,sum=0,checksum=0,walks=0;
    Output():least(2*N,0){}
    void hit(V i,bool plus,V p){
        V idx=2*i+plus;
        if(!least[idx])least[idx]=p;
        ++hits;
        sum+=U(p)*(idx+1);
        checksum^=(U(p)*0xcafed00d2367abefULL)^(U(idx+1)*p*p);
    }
    bool operator==(const Output& o)const{
        return least==o.least && hits==o.hits && sum==o.sum && checksum==o.checksum;
    }
};
static V slot(V key){return (key*2654435761u)>>22;}
static V canon(V x,V p){return std::min(x,p-x);}
template<int method>
static Output run(const std::vector<V>& primes){
    Output out;
    std::array<int,H> head;
    std::array<int,B> next;
    std::array<V,B> baby;
    for(V p:primes){
        V cls=p%8;
        if(cls==5)continue;
        bool minus=(cls==1||cls==7),plus=(cls==1||cls==3);
        if constexpr(method>=3){
            V d=(p%3==1?3:1)*(p%5==1?5:1);
            // 30 is divisible by 2d. Both signs vanish from this even power.
            if(d>1){
                V exponent=(p-1)/d;
                if(power(9*power(2,13%d,p)%p,exponent,p)!=1)continue;
            }
        }
        ++out.walks;
        V z=U(9)*power(2,n0,p)%p;
        V g=(U(1)<<step)%p;
        Mul forward(p,g);
        if constexpr(method==0){
            for(V i=0;i<N;++i){
                if(z==1||z==p-1)out.hit(i,z!=1,p);
                z=forward(z);
            }
        }else{
            head.fill(-1);
            for(V u=0;u<B;++u){
                baby[u]=z;
                V j=slot(method%2==0?canon(z,p):z);
                next[u]=head[j];head[j]=u;
                z=forward(z);
            }
            Mul big(p,power(g,p-1-B%(p-1),p));
            V y=1;
            for(V v=0;v<N;v+=B){
                if constexpr(method%2==1){
                    if(minus)for(int u=head[slot(y)];u>=0;u=next[u])
                        if(baby[u]==y)out.hit(v+u,false,p);
                    if(plus)for(int u=head[slot(p-y)];u>=0;u=next[u])
                        if(baby[u]==p-y)out.hit(v+u,true,p);
                }else{
                    for(int u=head[slot(canon(y,p))];u>=0;u=next[u]){
                        if(baby[u]==y)out.hit(v+u,false,p);
                        if(baby[u]==p-y)out.hit(v+u,true,p);
                    }
                }
                y=big(y);
            }
        }
    }
    return out;
}
int main(int argc,char**argv){
    if(argc!=3)throw std::invalid_argument("log2 bound and repetitions (0 to omit linear)");
    int bits=std::stoi(argv[1]),reps=std::stoi(argv[2]);
    if(bits<8||bits>27||reps<0||reps>9)throw std::invalid_argument("unsupported benchmark size");
    V lim=V(1)<<bits;
    std::vector<uint8_t> marked(lim);
    std::vector<V> primes;
    for(V p=3;p<lim;p+=2){
        if(marked[p])continue;
        if(p>3)primes.push_back(p);
        if(p<lim/p)for(V j=p*p;j<lim;j+=2*p)marked[j]=1;
    }
    Output ref;
    bool have=false;
    std::cerr<<"bound,rep,method,ns,primes,hits,sum,checksum,walks\n";
    int methods=reps?5:4;
    for(int r=0;r<(reps?reps:4);++r){
        for(int i=0;i<methods;++i){
            int method=(i+r)%methods+(reps?0:1);
            auto t=Clock::now();
            auto got=method==0?run<0>(primes):method==1?run<1>(primes):method==2?run<2>(primes):method==3?run<3>(primes):run<4>(primes);
            auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-t).count();
            if(!have){ref=got;have=true;}
            if(!(got==ref))throw std::logic_error("disagreement");
            std::cerr<<lim<<','<<r<<','<<method<<','<<ns<<','<<primes.size()<<','<<got.hits<<','<<got.sum<<','<<got.checksum<<','<<got.walks<<std::endl;
        }
    }
    std::cout<<"n,minus,plus\n";
    for(V i=0;i<N;++i)std::cout<<n0+i*step<<','<<ref.least[2*i]<<','<<ref.least[2*i+1]<<'\n';
}
