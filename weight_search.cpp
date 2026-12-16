// Find p=a*D+1 with a odd and (9*2^n)^a=1 mod p. The Python side
// must prove primality and check the roots before using any output.
#include <cstdint>
#include <iostream>
#include <vector>
#include <chrono>
#include <stdexcept>
#include <algorithm>
#include <dispatch/dispatch.h>
#include <string>
using U=uint64_t;
using W=__uint128_t;
struct Mod {
    U p,v,r;
    explicit Mod(U q):p(q){
        v=(3*p)^2;
        for(int i=0;i<4;++i)v*=2-p*v;
        r=(U(0)-p)%p;
    }
    U mul(U a,U b) const{
        W t=W(a)*b;
        U h=U(t>>64),s=U(W(U(t)*v)*p>>64);
        return h>=s?h-s:h+p-s;
    }
    U pow(U x,U e) const{
        U y=r;
        while(e){
            if(e&1)y=mul(y,x);
            x=mul(x,x);
            e>>=1;
        }
        return y;
    }
};
static bool check(U a,U p,U n){
    Mod ring(p);
    U z=ring.pow((ring.r*2)%p,n);
    z=(z*9)%p; // p<2^60
    if(ring.pow(z,a)!=ring.r)return false;
    for(U b:{2u,3u,5u,7u,11u,13u,17u}){
        U x=ring.pow((W(b)*ring.r)%p,(p-1)/2);
        if(x!=ring.r&&x!=p-ring.r)return false;
    }
    return true;
}
static void search(U n,unsigned logd,bool threaded,bool compact,U sector=0,unsigned need=1){
    const U D=U(1)<<logd,lim=1<<15,chunk=threaded?1<<16:1<<19,tasks=threaded?32:1;
    const auto start=std::chrono::steady_clock::now();
    U checked=0;
    std::vector<unsigned> primes,invs;
    for(unsigned j=3;j<lim;j+=2){
        bool ok=true;
        for(auto p:primes){
            if(p*p>j)break;
            if(!(j%p)){ok=false;break;}
        }
        if(!ok)continue;
        unsigned inv=j-1;
        for(unsigned t=0;t<logd;++t)inv=(inv+(inv&1)*j)/2;
        primes.push_back(j);invs.push_back(inv);
    }
    const U end=U(1)<<((compact?58:60)-logd);
    const U start_a=sector?sector*(end/64):(compact?3*(end/4):end/2);
    for(U first=start_a+1;first<end;first+=2*chunk*tasks){
        std::vector<std::vector<U>> winner(tasks);
        std::vector<U> counts(tasks);
        auto scan=[&](size_t t){
            U base=first+2*chunk*t;
            std::vector<uint8_t> mark(chunk);
            for(size_t i=0;i<primes.size();++i){
                U p=primes[i],u=(invs[i]+p-base%p)%p;
                u=(u+(u&1)*p)/2;
                for(;u<chunk;u+=p)mark[u]=1;
            }
            U tested=0;
            for(U i=0;i<chunk && base+2*i<end;++i){
                if(mark[i])continue;
                U a=base+2*i,p=D*a+1;
                ++tested;
                if(check(a,p,n)){
                    winner[t].push_back(a);
                    if(need==1)break;
                }
            }
            counts[t]=tested;
        };
        if(threaded)dispatch_apply_f(tasks,dispatch_get_global_queue(DISPATCH_QUEUE_PRIORITY_DEFAULT,0),
             &scan,[](void* f,size_t t){(*static_cast<decltype(scan)*>(f))(t);});
        else scan(0);
        // Report the same first hit and serial search index in both modes.
        for(size_t t=0;t<tasks;t++){
            checked+=counts[t];
            for(U a:winner[t]){
                std::cout<<n<<','<<logd<<','<<D*a+1<<','<<a<<','<<checked<<','
                         <<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;
                if(--need==0)return;
            }
        }
    }
    throw std::logic_error("no prime in interval");
}
int main(int argc,char**argv){
    if(argc==5&&std::string(argv[1])=="--many"){
        unsigned l=std::stoul(argv[3]),count=std::stoul(argv[4]);
        if(l<3||l>25||!count)throw std::invalid_argument("bad range");
        std::cout<<"n,logd,p,a,block_checked,seconds\n";
        search(std::stoull(argv[2]),l,true,false,0,count);
        return 0;
    }
    bool pair=argc>1 && std::string(argv[1])=="--pair";
    bool compact=argc>1 && std::string(argv[1])=="--compact";
    bool threaded=pair||compact||(argc>1 && std::string(argv[1])=="--parallel");
    if(argc<3+threaded||(argc-threaded)%2!=1)throw std::invalid_argument("supply n logD pairs");
    std::cout<<"n,logd,p,a,checked,seconds\n";
    for(int i=1+threaded;i<argc;i+=2){
        int l=std::stoi(argv[i+1]);
        if(l<3||l>25)throw std::invalid_argument("bad length");
        if(pair){
            search(std::stoull(argv[i]),l,true,false,62);
            search(std::stoull(argv[i]),l,true,false,60);
        }else search(std::stoull(argv[i]),l,threaded,compact);
    }
}
