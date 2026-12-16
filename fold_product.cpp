// Fold an n by r family of factors 1-z^(i+n*j) into one packed product.
// The unit test needs no field operations. Uses GMP for integer arithmetic.
#include <gmpxx.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
using Z=mpz_class;
using U=unsigned long;
using Clock=std::chrono::steady_clock;

static Z mul(const Z& a,const Z& b,const Z& mod){
    Z result;
    mpz_mul(result.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
    mpz_mod(result.get_mpz_t(),result.get_mpz_t(),mod.get_mpz_t());
    return result;
}
static Z power(const Z& b,U k,const Z& mod){
    Z result;
    mpz_powm_ui(result.get_mpz_t(),b.get_mpz_t(),k,mod.get_mpz_t());
    return result;
}
static Z gcdz(const Z& a,const Z& b){
    Z g;
    mpz_gcd(g.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
    return g;
}
static U bits(const Z& a){return mpz_sizeinbase(a.get_mpz_t(),2);}
static U integer(const char* s){
    Z v(s,10);
    if(v<0 || !v.fits_ulong_p())throw std::runtime_error("expected unsigned integer");
    return v.get_ui();
}
static bool prime_length(U p){
    if(p<3 || p%2==0)return false;
    for(U k=3;k<=p/k;k+=2)if(p%k==0)return false;
    return true;
}
static Z range_product(const Z& z,const Z& N,U start,U len){
    Z f=1,t=power(z,start,N);
    for(U i=0;i<len;i++){
        t=mul(t,z,N);
        f=mul(f,1-t,N);
    }
    return f;
}
static Z isolate(const Z& z,const Z& N,U start,U len){
    Z t=power(z,start,N);
    for(U i=0;i<len;i++){
        t=mul(t,z,N);
        Z g=gcdz(1-t,N);
        if(1<g && g<N)return g;
    }
    return 0;
}
static void write_slot(std::vector<uint64_t>& buf,U i,U width,const Z& a){
    if(a<0 || bits(a)>64*width)throw std::runtime_error("slot overflow");
    mpz_export(&buf.at(i*width),nullptr,-1,sizeof(uint64_t),0,0,a.get_mpz_t());
}
static Z read_words(const uint64_t* buf,U words){
    Z result;
    mpz_import(result.get_mpz_t(),words,-1,sizeof(uint64_t),0,0,buf);
    return result;
}
struct Rows {
    std::vector<Z> rows;
    Z prefix,weight=1;
    U width=0;
    double multiply_s=0;
};
static Rows fold(const Z& z,const Z& N,U n,U r,const Z& first){
    // Each coefficient is the sum of at most n+1 products below N^2.
    U width=(2*bits(N)+bits(n+1)+63)/64;
    if(n>2000000 || r>2000002 || width>12000000/(n+r))
        throw std::runtime_error("packed search exceeds local memory budget");
    std::vector<Z> S(n+1),P(n+1);
    P[0]=1;
    for(U i=1;i<=n;i++)P[i]=mul(P[i-1],z,N);
    S[n]=1;
    for(U i=n;i>0;i--)S[i-1]=mul(S[i],1-P[i],N);
    Z w=P[n],tri=1,scale=1,ratio=1;
    for(U i=1;i<=n;i++){
        tri=mul(tri,first,N);
        if(i>1)tri=mul(tri,ratio,N);
        ratio=P[i];
        P[i]=tri;
    }
    ratio=1;
    Z left,right;
    {
        std::vector<uint64_t> buf((n+1)*width);
        for(U j=0;j<=n;j++){
            // P[j] currently contains first^j * z^C(j,2).
            Z c=mul(mul(S[j],S[n-j],N),P[j],N);
            if((j&1) && c!=0)c=N-c;
            P[j]=c;
        }
        // Descending scale increments are n-1,n-2,...,0.
        std::vector<Z> powers(n);
        powers[0]=1;
        for(U i=1;i<n;i++)powers[i]=mul(powers[i-1],w,N);
        for(U i=n;;i--){
            write_slot(buf,n-i,width,mul(P[i],scale,N));
            if(i==0)break;
            scale=mul(scale,powers[i-1],N);
        }
        left=read_words(buf.data(),buf.size());
    }
    {
        std::vector<uint64_t> buf((n+r)*width);
        tri=1;
        for(U i=0;i<n+r;i++){
            write_slot(buf,i,width,tri);
            tri=mul(tri,ratio,N);
            ratio=mul(ratio,w,N);
        }
        right=read_words(buf.data(),buf.size());
    }
    Rows out;
    out.prefix=S[0];
    // The output is the exact product times this independently computable scale.
    using Wide=__uint128_t;
    Wide exponent=Wide(r)*n*(n-1)/2;
    if(r>=3)exponent+=Wide(r)*(r-1)*(r-2)/6;
    if(exponent>std::numeric_limits<U>::max())throw std::runtime_error("weight exponent");
    out.weight=mul(power(out.prefix,r,N),power(w,U(exponent),N),N);
    out.width=width;
    auto start=Clock::now();
    Z result=left*right;
    out.multiply_s=std::chrono::duration<double>(Clock::now()-start).count();
    left=right=0;
    std::vector<uint64_t> buf((2*n+r)*width);
    mpz_export(buf.data(),nullptr,-1,sizeof(uint64_t),0,0,result.get_mpz_t());
    out.rows.reserve(r);
    for(U j=0;j<r;j++)
        out.rows.push_back(read_words(buf.data()+(n+j)*width,width)%N);
    return out;
}

struct Aggregate {
    Z score=1,factor=0,weight=1;
    U chunks=0, terms=0, largest=0, width=0, cap=500000;
    double packed=0;
};
// For a failing product, inspect its pieces without division modulo N.
static Z detect(const Z& value,const Z& N){
    Z g=gcdz(value,N);
    return (1<g && g<N)?g:Z(0);
}
static Z line(const Z& first,const Z& u,const Z& N,U length,Z* hit=nullptr){
    Z result=1,t=first;
    for(U i=0;i<length;i++){
        if(hit && *hit==0)*hit=detect(1-t,N);
        result=mul(result,1-t,N);
        t=mul(t,u,N);
    }
    return result;
}
// Split a progression into rectangles, bounding peak packed operand size.
static void band(Aggregate& a,const Z& z,const Z& N,U first,U step,U count){
    Z u=power(z,step,N);
    a.terms+=count;
    const U cap=std::min<U>(a.cap,4000000/((2*bits(N)+85)/64));
    if(!cap)throw std::runtime_error("slot exceeds budget");
    while(count){
        U len=std::min(count,3*cap*cap);
        Z root=sqrt(Z(len));
        U n=std::min(cap,root.get_ui()),r=len/n,tail=len-n*r;
        Z rho=power(z,first,N);
        Rows data=fold(u,N,n,r,rho);
        a.chunks++;
        a.weight=mul(a.weight,data.weight,N);
        a.packed+=data.multiply_s;
        a.largest=std::max(a.largest,n+r);
        a.width=data.width;
        Z product=1;
        for(const Z& row:data.rows)product=mul(product,row,N);
        Z last=power(z,first+step*n*r,N);
        if(tail)product=mul(product,line(last,u,N,tail),N);
        Z g=gcdz(product,N);
        if(g==N && a.factor==0){
            if(gcdz(data.prefix,N)>1)a.factor=isolate(z,N,0,n*step);
            else{
                for(U j=0;j<r && a.factor==0;j++){
                    Z h=gcdz(data.rows[j],N);
                    if(h==N){line(power(z,first+step*n*j,N),u,N,n,&a.factor);break;}
                    else if(h>1)a.factor=h;
                }
                if(a.factor==0 && tail)line(last,u,N,tail,&a.factor);
            }
        }else if(g>1 && g<N)a.factor=g;
        a.score=mul(a.score,product,N);
        count-=len;
        first+=step*len;
    }
}
// For k divisible by four, double k up to the last half. An odd k
// through K/4 is covered by a multiple of four. Other odd k = -p mod 4.
static Aggregate reduced(const Z& z,const Z& N,U k,U p,bool minus,bool retile){
    Aggregate a;
    if(retile)a.cap=385000;
    if(k>100000000000000UL)throw std::runtime_error("stream work budget");
    if(minus){
        U q=k/4;
        band(a,z,N,4*(q/2+1),4,q-q/2);
        U first=q+1+(4-(q+1+p)%4)%4;
        if(first<=k)band(a,z,N,first,4,1+(k-first)/4);
    }else band(a,z,N,k/2+1,1,k-k/2);
    return a;
}
static int run(int argc,char** argv){
    if(argc!=7)throw std::runtime_error("mode [fold|dump|direct|reduced|retile] family [minus|plus] x D seed K [full or number]");
    std::string mode=argv[1],family=argv[2];
    bool streamed=(mode=="reduced" || mode=="retile");
    if(mode!="fold" && mode!="dump" && mode!="direct" && !streamed)throw std::runtime_error("mode");
    U x=integer(argv[3]),d=integer(argv[4]),b=integer(argv[5]);
    if(!b || !d || x<2 || d>200000000/bits(x))throw std::runtime_error("input size");
    auto start=Clock::now();
    Z N;
    if(family=="minus" && x==2 && prime_length(d)){
        N=(Z(1)<<d)-1;
    }else if(family=="plus" && x%2==0 && (d&(d-1))==0 && d>=2){
        mpz_ui_pow_ui(N.get_mpz_t(),x,d);
        N+=1;
    }else throw std::runtime_error("need odd prime Mersenne length or even base and dyadic length");
    U m=2*d;
    Z need=(sqrt(N)-1)/m;
    Z requested=std::string(argv[6])=="full"?need:Z(integer(argv[6]));
    if(!requested.fits_ulong_p())throw std::runtime_error("target exceeds local index limit");
    U K=requested.get_ui();
    Z z=power(Z(b),m,N);
    Z root=sqrt(requested);
    U n=root.get_ui(),r=n?K/n:0,tail=K-n*r;
    if(mode=="direct" && K>300000000)throw std::runtime_error("direct loop limit");
    Z g=gcdz(b,N),factor=0;
    if(g>1 && g<N)factor=g;
    Z score=g;
    Rows data;
    Aggregate a;
    if(streamed){
        if(gcdz(z,N)!=1)throw std::runtime_error("choose a unit seed for reduced mode");
        a=reduced(z,N,K,d,family=="minus",mode=="retile");
        data.weight=a.weight;
        score=a.score;
        factor=a.factor;
        data.width=a.width;
        data.multiply_s=a.packed;
        n=r=tail=0;
    }else if(K && mode!="direct"){
        data=fold(z,N,n,r,z);
        for(const Z& row:data.rows)score=mul(score,row,N);
        if(tail)score=mul(score,range_product(z,N,n*r,tail),N);
        if(mode=="dump"){
            std::cout<<"rows";
            for(const Z& row:data.rows)std::cout<<','<<row;
            std::cout<<'\n';
        }
    }else if(K){
        score=mul(score,range_product(z,N,0,K),N);
    }
    g=gcdz(score,N);
    if(g>1 && g<N)factor=g;
    if(factor==0 && g==N && K && mode!="direct" && !streamed){
        if(gcdz(data.prefix,N)>1)factor=isolate(z,N,0,n);
        else{
            for(U j=0;j<r && factor==0;j++){
                Z h=gcdz(data.rows[j],N);
                if(h==N){factor=isolate(z,N,j*n,n);break;}
                else if(h>1)factor=h;
            }
            if(factor==0 && tail)factor=isolate(z,N,n*r,tail);
        }
    }
    if(factor && (factor<=1 || factor>=N || N%factor!=0))throw std::runtime_error("bad divisor");
    std::string outcome=factor!=0?"composite":g!=1?"unresolved":requested>=need?"prime":"screened";
    double elapsed=std::chrono::duration<double>(Clock::now()-start).count();
    std::cout<<"mode,family,x,D,seed,K,n,r,tail,slot_bits,status,factor,gcd,score,packed_seconds,total_seconds,terms,chunks,max_operand_slots,weight\n"
             <<mode<<','<<family<<','<<x<<','<<d<<','<<b<<','<<K<<','<<n<<','<<r<<','<<tail<<','
             <<64*data.width<<','<<outcome<<','<<factor<<','<<g<<','<<score<<','<<data.multiply_s<<','<<elapsed<<','
             <<(streamed?a.terms:K)<<','<<(streamed?a.chunks:U(mode!="direct" && K))<<','
             <<(streamed?a.largest:mode=="direct"?0:n+r)<<','<<data.weight<<'\n';
    return 0;
}
int main(int argc,char** argv){
    try{return run(argc,argv);}
    catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
