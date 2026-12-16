// Matched GMP comparison. One determinant over the product vs two reduced ones.
// No primality oracle or precomputed witnesses are used to choose the inputs.
#include <gmpxx.h>
#include <iostream>
#include <algorithm>
#include <cstring>
#include <chrono>
#include <stdexcept>
using Z=mpz_class;
using Clock=std::chrono::steady_clock;

static Z evaluate(unsigned n,unsigned long k,const Z& modulus){
    Z a=2,b=9,c;
    for(int i=63-__builtin_clzl(k);i>=0;--i){
        c=(a*b-9)%modulus;
        if((k>>i)&1){
            b=(b*b-2)%modulus;
            a.swap(c);
        }else{
            a=(a*a-2)%modulus;
            b.swap(c);
        }
    }
    for(unsigned j=0;j<n-2;++j) a=(a*a-2)%modulus;
    if(a<0)a+=modulus;
    return a;
}
static Z run(unsigned n,unsigned long k,bool packed){
    Z m=Z(k)<<n;
    Z p=m+1,q=m-1;
    if(packed){
        Z B=m*m-1;
        return gcd(B,evaluate(n,k,B));
    }
    Z u=evaluate(n,k,p),v=evaluate(n,k,q);
    return (u==0?p:Z(1))*(v==0?q:Z(1));
}
int main(int argc,char** argv){
    if(argc!=2|| (strcmp(argv[1],"first") && strcmp(argv[1],"bench")))
        throw std::invalid_argument("use first or bench, with n k rows on stdin");
    bool first=!strcmp(argv[1],"first");
    unsigned n;
    unsigned long k;
    long count=0;
    auto start=Clock::now();
    if(!first)std::cout<<"n,k,rep,packed_ns,separate_ns,minus,plus\n";
    while(std::cin>>n>>k){
        if(n<3 || n>20000 || !k || !(k&1) || Z(k)+2 >= (Z(1)<<n))
            throw std::invalid_argument("size or parity");
        Z m=Z(k)<<n,p=m+1,q=m-1,B=m*m-1;
        if(m%231!=39 && m%231!=60)throw std::invalid_argument("wrong class");
        ++count;
        if(first){
            Z H=run(n,k,true);
            if(H!=1 && H!=q && H!=p && H!=B)throw std::logic_error("invalid support");
            if(H==B){
                std::cout<<n<<','<<k<<','<<count<<','<<std::chrono::duration<double>(Clock::now()-start).count()<<'\n';
                return 0;
            }
        }else{
            for(int rep=0;rep<6;++rep){
                Z r[2];
                long long times[2];
                for(int z=0;z<2;++z){
                    int i=(z+rep)%2;
                    auto t=Clock::now();
                    r[i]=run(n,k,i==0);
                    times[i]=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-t).count();
                }
                if(r[0]!=r[1])throw std::logic_error("support mismatch");
                std::cout<<n<<','<<k<<','<<rep<<','<<times[0]<<','<<times[1]<<','<<(r[0]%q==0)<<','<<(r[0]%p==0)<<'\n';
            }
        }
    }
    if(first)std::cout<<"no pair in "<<count<<" rows\n";
}
