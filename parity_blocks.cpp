// Fold the parity tensor for a=-1 onto m cyclic buckets. No factor input.
// Rational slopes yield O(m^2 N^(2/3) log N) word operations.
#include <cstdint>
#include <iostream>
#include <chrono>
#include <stdexcept>
#include <numeric>
#include <algorithm>
#include <cmath>
using I=std::int64_t;
using W=__int128_t;
using Clock=std::chrono::steady_clock;
static I mod(W a,I m){I r=a%m;return r<0?r+m:r;}
static W floor_div(W a,I m){return a/m-(a%m<0);}

// Sum_{i=0}^{len-1} floor((s*i+b)/d) for nonnegative data.
static I sumfloor(I len,I d,I s,I b){
    I z=0;
    for(;;){
        if(s>=d){z+=len*(len-1)/2*(s/d);s%=d;}
        if(b>=d){z+=len*(b/d);b%=d;}
        I y=s*len+b;
        if(y<d)return z;
        len=y/d;b=y%d;std::swap(s,d);
    }
}

struct Fold {
    I n,m,inv=0,mask=0,blocks=0,pieces=0;
    Fold(I n_,I m_):n(n_),m(m_){
        if(n<3||n%2==0||n>(I(1)<<50)||m<3||m>61||std::gcd(n,m)!=1)
            throw std::invalid_argument("odd 3..2^50, coprime width 3..61");
        while(inv*n%m!=1)++inv;
    }
    void piece(I c,I lo,I end,I a,I b,W u,I sign){
        ++pieces;
        I d=m*b,s=mod(sign*a*m,d);
        // At m=3 the two nonzero possible bucket bits agree, and bucket
        // zero is one of them, by reflection of all nonzero residues.
        for(I j=lo;j<std::min(end,lo+m);++j){
            I len=(end-1-j)/m+1,x=(c+j)%m;
            I base=mod(u+sign*a*j,d);
            I t=mod(sign*x*x,m);
            for(I r=0;r<(m==3?1:m);r++){
                I v=mod((t-r)*inv,m);
                I w=base+b*(m-1-v);
                I count=sumfloor(len,d,s,w+b)-sumfloor(len,d,s,w);
                if(count%2)mask^=I(1)<<r;
            }
        }
    }
    I compute(){
        I length=std::cbrt((long double)n);
        while(W(length)*length*length>n)--length;
        while(W(length+1)*(length+1)*(length+1)<=n)++length;
        for(I c=1;c<=n/2;c+=length){
            ++blocks;
            I stop=std::min(length,n/2-c+1);
            // Continued-fraction convergent of 2c/n with last denominator <= L.
            I z=2*c,y=n,a0=0,a=1,b0=1,b=0;
            while(y){
                I t=z/y;
                if(t*b+b0>length)break;
                I tmp=z%y;z=y;y=tmp;
                tmp=t*b+b0;b0=b;b=tmp;
                tmp=t*a+a0;a0=a;a=tmp;
            }
            I delta=I(W(2)*c*b-W(a)*n);
            W num=W(b)*c*c, C=num/n;
            I R=num%n;
            if(b<1||b>length||W(std::abs(delta))*length>n)throw std::runtime_error("slope");
            auto Q=[&](I j)->W{return R+W(j)*(delta+b*j);};
            // The discrete first difference is delta + b*(2j+1).
            I split=std::clamp<I>((-delta+b-1)/(2*b),0,stop);
            for(I sign:{1,-1}){
                for(I lo=0;lo<stop;){
                    I end=lo<split?split:stop;
                    W e=floor_div(sign*Q(lo),n);
                    if(floor_div(sign*Q(end-1),n)!=e){
                        I l=lo,r=end-1;
                        while(r-l>1){
                            I mid=(l+r)/2;
                            if(floor_div(sign*Q(mid),n)==e)l=mid;else r=mid;
                        }
                        end=r;
                    }
                    piece(c,lo,end,a,b,sign*C+e,sign);
                    lo=end;
                }
            }
        }
        if(m==3 && mask)mask|=I(1)<<(n%3);
        return mask;
    }
};
static I brute(I n,I m){
    I v=0;
    for(I i=1;i<=n/2;i++){
        I t=I(W(i)*i%n);
        v^=(I(1)<<(t%m))^(I(1)<<(((n-t)%n)%m));
    }
    return v;
}
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="check"){
        I tests=0;
        for(I n=3;n<=1801;n+=2)for(I m:{3,4,5,7,9,11,13,17,23,29}){
            if(std::gcd(n,m)!=1)continue;
            if(Fold(n,m).compute()!=brute(n,m)){std::cerr<<n<<' '<<m<<'\n';return 1;}
            ++tests;
        }
        std::cout<<tests<<" cases agree\n";return 0;
    }
    I n,m;
    std::cout<<"N,width,mask,blocks,pieces,elapsed_ns\n";
    while(std::cin>>n>>m){
        auto start=Clock::now();
        Fold f(n,m);
        I result=f.compute();
        auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start).count();
        std::cout<<n<<','<<m<<','<<result<<','<<f.blocks<<','<<f.pieces<<','<<ns<<std::endl;
    }
}
