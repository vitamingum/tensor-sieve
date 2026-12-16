// Every divisor of 2^p-1 is 1 mod m=2p (p odd prime).
// Replace a block of possible factor pairs by at most three integer lines.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using W=__uint128_t;
using U=std::uint64_t;
using Clock=std::chrono::steady_clock;
static U root(W w){
    U z=std::sqrt((double)w);
    while(W(z+1)*(z+1)<=w)++z;
    while(W(z)*z>w)--z;
    return z;
}
static U cube(W w){
    U z=std::cbrt((double)w);
    while(W(z+1)*(z+1)*(z+1)<=w)++z;
    while(W(z)*z*z>w)--z;
    return z;
}
static const auto possible=[]{
    std::array<bool,4096> z{};
    for(U i=0;i<z.size();i++)z[i*i%z.size()]=true;
    return z;
}();
struct Result{
    U small=0,blocks=0,lines=0,sqrts=0;
    std::vector<U> divisors;
};
static bool exponent_ok(U p){
    if(p<3||p>89||p%2==0)return false;
    for(U i=3;i*i<=p;i+=2)if(p%i==0)return false;
    return true;
}
static Result solve(U p,U multiplier){
    if(!exponent_ok(p)||multiplier>1024)throw std::invalid_argument("odd prime 3..89, cutoff 0..1024");
    W n=(W(1)<<p)-1;
    U r=root(n),C=cube(n)+1,m=2*p,m2=m*m,R=(n+1)%m2;
    U last=multiplier?std::min(r,std::max(multiplier*C,m2)):r;
    U c=m+1;
    Result out;
    for(;c<=last;c+=m){
        ++out.small;
        if(n%c==0)out.divisors.push_back(c);
    }
    for(;c<=r;){
        U len=std::min(c/C,(r-c)/m+1);
        // Approximate (N/c^2-1)/m by A/B. Multiplying c by m here
        // would give the wrong slope: the step in x is m and in the
        // coordinate x+y-R the lattice spacing is m^2.
        W u=n-W(c)*c,v=W(c)*c*m;
        U ap=0,A=1,bp=1,B=0;
        while(v){
            W t=u/v;
            if(B&&t>(len-bp)/B)break;
            W rem=u-t*v;u=v;v=rem;
            U aa=U(t)*A+ap,bb=U(t)*B+bp;
            ap=A;A=aa;bp=B;B=bb;
        }
        auto ordinate=[&](U j)->U{
            U x=c+m*j;
            return U((B*(n+W(x)*(x-R)))/(W(m2)*x))+A*j;
        };
        U lo=ordinate(0),hi=std::max(lo,ordinate(len-1));
        if(B==0||hi-lo>2)throw std::runtime_error("strip bound");
        U left=B+m*A;
        W offset=W(m)*A*c+W(B)*R;
        W four=4*W(left)*B*n;
        ++out.blocks;
        for(U t=lo;t<=hi;t++){
            ++out.lines;
            // (B+mA)x + B y = m^2 t + m A c + B R
            W s=W(t)*m2+offset;
            if(s>=(W(1)<<63))throw std::runtime_error("line too large");
            if(s*s<four)continue;
            W discr=s*s-four;
            if(!possible[U(discr)&4095])continue;
            ++out.sqrts;
            U d=root(discr);
            if(W(d)*d!=discr)continue;
            for(U sign=0;sign<=(d!=0);sign++){
                W numerator=sign?s+d:s-d;
                if(numerator%(2*left))continue;
                U f=numerator/(2*left);
                if(f>=c&&f<c+m*len&&f%m==1&&n%f==0)out.divisors.push_back(f);
            }
        }
        c+=m*len;
    }
    std::sort(out.divisors.begin(),out.divisors.end());
    if(std::adjacent_find(out.divisors.begin(),out.divisors.end())!=out.divisors.end())throw std::logic_error("double count");
    return out;
}
int main(int argc,char**argv){
    try{
        if(argc==2&&std::string(argv[1])=="check"){
            for(U p=3;p<=61;p+=2)if(exponent_ok(p)){
                auto base=solve(p,0);
                for(U cut:{1,7,64})if(solve(p,cut).divisors!=base.divisors)throw std::runtime_error("mismatch");
            }
            std::cout<<"all exponents through 61 matched\n";return 0;
        }
        std::cout<<"p,cut,rank,small_rows,blocks,lines,root_tests,elapsed_ns,lower_divisors\n";
        U p,cut;
        while(std::cin>>p>>cut){
            auto now=Clock::now();
            auto s=solve(p,cut);
            auto dt=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-now).count();
            std::cout<<p<<','<<cut<<','<<2*s.divisors.size()<<','<<s.small<<','<<s.blocks<<','
                     <<s.lines<<','<<s.sqrts<<','<<dt<<',';
            bool first=true;
            for(U f:s.divisors){if(!first)std::cout<<' ';first=false;std::cout<<f;}
            std::cout<<std::endl;
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
