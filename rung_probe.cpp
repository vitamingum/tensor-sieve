// One exact prefix query over the integers. No access to any saved ladder.
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
using Z=mpz_class;
int main(){
    const unsigned n=136279843,j=20;
    Z u=0,v=1;
    for(unsigned i=0;i<9;i++){Z t=9*v-u;u=v;v=t;}
    Z x=2*v-9*u;
    if(x!=345946302||x*x-77*u*u!=4)throw std::logic_error("wrong seed");
    for(unsigned i=1;i<j;i++){u*=x;x=x*x-2;}
    if(x*x-77*u*u!=4)throw std::logic_error("Pell identity");
    Z base=2,y;
    mpz_powm_ui(y.get_mpz_t(),base.get_mpz_t(),n,u.get_mpz_t());
    Z r=(9*y-1)%u, g=gcd(u,r);
    Z N=(Z(9)<<n)-1;
    Z full=gcd(N,77*u*u);
    if(r!=N%u||gcd(N,77)!=1||(g==1)!=(full==1))
        throw std::logic_error("prefix check");
    std::cout<<"n,rung,trace,ubits,small_gcd,gcd\n"<<n<<','<<j<<",345946302,"
             <<mpz_sizeinbase(u.get_mpz_t(),2)<<','<<g<<','<<full<<'\n';
}
