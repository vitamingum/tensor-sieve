// Independent full-size GMP Jacobi checks. The modulus is not assumed prime.
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
using Z=mpz_class;
int main(){
    const unsigned n=136279843;
    Z N=(Z(9)<<n)-1,A=Z(3)<<((n+1)/2);
    auto symbol=[&](const Z& x){return mpz_jacobi(x.get_mpz_t(),N.get_mpz_t());};
    if(symbol(Z(346113858)*346113858-4)!=1)throw std::logic_error("other branch");
    std::cout<<"n,d,constant,A_multiplier,plus,minus\n";
    for(int i:{0,2,-2,1,-1}){
        int c=9+(i==2||i==-2?377*i:0),m=(i==1||i==-1?377*i:0);
        Z x=c+m*A;
        auto u=symbol(x+2),v=symbol(x-2);
        std::cout<<n<<",377,"<<c<<','<<m<<','<<u<<','<<v<<std::endl;
        if(u!=-1||v!=1)throw std::logic_error("wrong sign pair");
    }
}
