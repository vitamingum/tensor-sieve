// Independent Jacobi check for the fixed GPU timing benchmark. Never submits work.
#include <chrono>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <vector>
using Z=mpz_class;
int main(int argc,char** argv) {
    if(argc!=2) return 2;
    constexpr unsigned n=150000001;
    constexpr unsigned long q=18900000127UL;
    std::vector<unsigned char> bytes(4*((n+31)/32));
    std::ifstream f(argv[1],std::ios::binary);
    if(!f.read(reinterpret_cast<char*>(bytes.data()),bytes.size()) || f.peek()!=EOF)
        throw std::runtime_error("Wrong residue length");
    Z x,N=(Z(1)<<n)-1;
    mpz_import(x.get_mpz_t(),bytes.size(),-1,1,0,0,bytes.data());
    Z ref=4;
    for(unsigned j=0;j<1000;j++) ref=(ref*ref-2)%q;
    if(x>=N || x%q!=ref || N%q!=0) throw std::runtime_error("Wrong projection");
    x-=2;
    auto begin=std::chrono::steady_clock::now();
    int symbol=mpz_jacobi(x.get_mpz_t(),N.get_mpz_t());
    double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
    std::cout<<"n,steps,q,residue_mod_q,jacobi,seconds\n"
             <<n<<",1000,"<<q<<','<<ref<<','<<symbol<<','<<sec<<'\n';
    if(symbol!=-1) return 1;
}
