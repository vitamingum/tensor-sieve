// Optional large example. The builder explicitly uses the known factor.
// The checker reads only the base, the four positions, and the signed digit row.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using I=int64_t;
using W=__int128_t;
constexpr I D=1<<22, X=6469693230LL;

static void build(const char* path){
    constexpr I q=247274277961729LL;
    auto mul=[](I a,I b){return I((W(a)*b)%q);};
    std::unordered_map<I,std::pair<I,I>> tags;
    I t=1,r=0,u=0,v=0,three=0;
    for(I i=1;i<D;i++){
        t=mul(t,X);
        I z=t+1,tag=z;
        for(I l=1;l<2*D;l*=2)tag=mul(tag,tag);
        if(tag==1)++three;
        if(r)continue;
        auto item=tags.emplace(tag,std::make_pair(i,z));
        if(!item.second){
            auto [a,b]=item.first->second;
            for(I j=0;j<2*D;j++){
                if(z==b && j>i && j+a<D){r=i;u=j;v=j+a;break;}
                b=mul(b,X);
            }
        }
    }
    if(!r||three||mul(t,X)!=q-1)throw std::runtime_error("unexpected support");
    std::cerr<<"three-term hits "<<three<<", taps 0 "<<r<<" "<<u<<" "<<v<<"\n";
    std::vector<I> b(D);
    I current=1;
    for(I k=0;k<D;k++){
        I j=(D-k)%D;
        W z=W(X)*current;
        I digit=(z+(z>=0?q/2:-q/2))/q;
        b[j]=digit;
        current=I(z-W(q)*digit);
        if(!j)current=-current;
    }
    if(current!=1)throw std::runtime_error("bad boundary");
    std::ofstream out(path,std::ios::binary);
    for(I a:{r,u,v})out.write(reinterpret_cast<const char*>(&a),sizeof(I));
    out.write(reinterpret_cast<const char*>(b.data()),b.size()*sizeof(I));
    if(!out)throw std::runtime_error("write");
}
static void check(const char* path){
    using Clock=std::chrono::steady_clock;
    auto start=Clock::now();
    std::ifstream in(path,std::ios::binary);
    I r,u,v;
    for(I* a:{&r,&u,&v})in.read(reinterpret_cast<char*>(a),sizeof(I));
    std::vector<I> b(D);
    in.read(reinterpret_cast<char*>(b.data()),D*sizeof(I));
    if(!in||in.peek()!=EOF||!(0<r&&r<u&&u<v&&v<D))throw std::runtime_error("format");
    I peak=0;
    for(I t:b){
        if(t< -X/2 || t>X/2)throw std::runtime_error("bound");
        peak=std::max(peak,I(std::abs(t)));
    }
    if(!peak)throw std::runtime_error("zero");
    auto read=Clock::now();
    auto digit=[&](I j){return j<0?-b[D+j]:b[j];};
    auto sum=[&](I j){return b[j]+digit(j-r)-digit(j-u)-digit(j-v);};
    auto nearest=[](I z){return (z+(z>=0?X/2:-X/2))/X;};
    I prev=-nearest(sum(D-1)),hist[3]={};
    for(I j=0;j<D;j++){
        I z=sum(j),h=nearest(z);
        if(h< -1||h>1||z!=X*h-prev)throw std::runtime_error("local equation");
        hist[1+h]++;
        prev=h;
    }
    auto end=Clock::now();
    std::cout<<"D,base,tap1,tap2,tap3,max_digit,minus,zero,plus,read_and_bound_ns,verify_ns\n"
        <<D<<','<<X<<','<<r<<','<<u<<','<<v<<','<<peak<<','<<hist[0]<<','<<hist[1]<<','<<hist[2]<<','
        <<std::chrono::duration_cast<std::chrono::nanoseconds>(read-start).count()<<','
        <<std::chrono::duration_cast<std::chrono::nanoseconds>(end-read).count()<<'\n';
}
int main(int argc,char**argv){
    try{
        if(argc!=3)return 2;
        if(std::string(argv[1])=="build")build(argv[2]);
        else if(std::string(argv[1])=="check")check(argv[2]);
        else return 2;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
