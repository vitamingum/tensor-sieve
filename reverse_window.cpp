// Exact reverse product sieve in a short interval. Every unordered
// factor pair is generated once, including the diagonal. No prime input.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
using U=std::uint64_t;
using S=std::int64_t;
using W=__uint128_t;
using Clock=std::chrono::steady_clock;
static U square_root(U v){
    U k=std::sqrt(double(v));
    while((k+1)*(k+1)<=v)++k;
    while(k*k>v)--k;
    return k;
}
static U cube_root(U v){
    U k=std::cbrt(double(v));
    while(W(k+1)*(k+1)*(k+1)<=v)++k;
    while(W(k)*k*k>v)--k;
    return k;
}
struct Entry {
    U rank=0,first=0;
    bool operator==(const Entry& e)const{return rank==e.rank && first==e.first;}
};
struct Window {
    U low,high,r,C,small=0,blocks=0,lines=0,checked=0,hits=0;
    std::vector<Entry> table;
    Window(U l,U h):low(l),high(h){
        if(low<2||low>high||high>U(std::numeric_limits<S>::max()))throw std::invalid_argument("2 <= low <= high < 2^63");
        r=square_root(high);C=cube_root(high)+1;
        if(high-low>=C)throw std::invalid_argument("window wider than floor(cuberoot(high))+1");
        table.resize(high-low+1);
    }
    void emit(U x,U y){
        U n=x*y;
        if(y<x||n<low||n>high)return;
        auto& e=table[n-low];
        if(!e.first||e.first>x)e.first=x;
        e.rank+=x==y?1:2;
        ++hits;
    }
    void rows(U last){
        for(U x=2;x<=last;x++){
            U y=std::max(x,(low+x-1)/x);
            for(;x*y<=high;y++)emit(x,y);
        }
        small=last-1;
    }
    // Enumerate only the part of a line (x+B*k, y-A*k) inside the band.
    void line(U x,U y,U A,U B,U len){
        if(len==0||x>y)return;
        len=std::min(len,(y-x)/(A+B)+1);
        auto paint=[&](U i,U end){
            checked+=end-i;
            for(;i<end;i++)emit(x+B*i,y-A*i);
        };
        if(len<=12){paint(0,len);return;}
        auto product=[&](U i)->U{return (x+B*i)*(y-A*i);};
        S change=S(B*y)-S(A*x),q=S(A*B);
        // Products on a line form a concave quadratic.
        U peak=change<=0?0:std::min(len-1,U((change+q)/(2*q)));
        auto first=[&](U l,U h,auto accept){
            while(l<h){
                U k=(l+h)/2;
                if(accept(product(k)))h=k;else l=k+1;
            }
            return l;
        };
        U i=first(0,peak+1,[&](U n){return n>=low;});
        U j=first(i,peak+1,[&](U n){return n>high;});
        paint(i,j);
        i=first(peak+1,len,[&](U n){return n<=high;});
        j=first(i,len,[&](U n){return n<low;});
        paint(i,j);
    }
    // Exact floor B*N/d without overflowing a machine word, B<=d/C.
    static U scale(U B,U N,U d){
        return B*(N/d)+B*(N%d)/d;
    }
    void run(U cut){
        if(!cut||cut>100000)throw std::invalid_argument("bad cutoff");
        U stop=std::min(r,cut*C);
        rows(stop);
        for(U c=stop+1;c<=r;){
            U len=std::min(c/C,r+1-c);
            // Approximate high/c^2 by the final convergent with B<=len.
            U h=high,k=c*c,ap=0,A=1,bp=1,B=0;
            bool positive=true;
            while(k){
                U t=h/k;
                if(B&&t>(len-bp)/B)break;
                U rem=h%k;h=k;k=rem;
                U a2=t*A+ap,b2=t*B+bp;
                ap=A;A=a2;bp=B;B=b2;
                positive=!positive;
            }
            // A*bp - ap*B = +/-1.
            U inv=B==1?0:(positive?bp:B-bp);
            U t0=scale(B,low,c);
            U t1=std::max(scale(B,high,c),scale(B,high,c+len-1)+A*(len-1));
            if(!B||!A||t1<t0||t1-t0>3||inv*A%B!=1%B)throw std::runtime_error("line bound");
            ++blocks;
            lines+=t1-t0+1;
            for(U t=t0;t<=t1;t++){
                U j=(t%B)*inv%B;
                if(t<A*j)continue;
                line(c+j,(t-A*j)/B,A,B,(len-1-j)/B+1);
            }
            c+=len;
        }
    }
    void output(U cut,U ns,const char* file){
        U primes=0,firstprime=0,lastprime=0,digest=14695981039346656037ULL,total=0;
        std::ofstream stream;
        if(file){stream.open(file);if(!stream)throw std::runtime_error("cannot write output");stream<<"N,rank,least_factor_or_zero\n";}
        for(U i=0;i<table.size();i++){
            auto e=table[i];U n=low+i;
            if(e.rank==0){++primes;if(!firstprime)firstprime=n;lastprime=n;}
            else if(e.first<2||n%e.first)throw std::runtime_error("invalid witness");
            total+=e.rank;
            digest=(digest^e.rank)*1099511628211ULL;
            digest=(digest^e.first)*1099511628211ULL;
            if(file)stream<<n<<','<<e.rank<<','<<e.first<<'\n';
        }
        std::cout<<low<<','<<high<<','<<cut<<','<<primes<<','<<firstprime<<','<<lastprime
            <<','<<hits<<','<<total<<','<<small<<','<<blocks<<','<<lines<<','<<checked<<','
            <<digest<<','<<ns<<std::endl;
    }
};
static void selfcheck(){
    U seed=17,ncases=0;
    for(U t=0;t<650;t++){
        seed=seed*6364136223846793005ULL+1;
        U high=t<240?t+2:100+seed%1000000000000ULL;
        U width=std::min(high-1,cube_root(high)+1);
        U lo=high-(t%3==0?width-1:seed%width);
        Window a(lo,high),b(lo,high);
        a.run(1);b.rows(b.r);
        if(a.table!=b.table||a.hits!=b.hits)throw std::runtime_error("mismatch at "+std::to_string(high));
        ncases+=a.table.size();
    }
    std::cout<<"650 bands, "<<ncases<<" entries agree\n";
}
int main(int argc,char**argv){
    try {
        if(argc==2&&std::string(argv[1])=="check"){selfcheck();return 0;}
        if(argc>2)throw std::invalid_argument("pass at most one output path");
        U low,high,cut;
        std::cout<<"low,high,cut,primes,firstprime,lastprime,pairs,rank_sum,rows,blocks,lines,line_tests,digest,elapsed_ns\n";
        while(std::cin>>low>>high>>cut){
            auto t=Clock::now();
            Window w(low,high);
            if(cut)w.run(cut);else w.rows(w.r);
            auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-t).count();
            w.output(cut,ns,argc==2?argv[1]:nullptr);
            if(argc==2)break;
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
