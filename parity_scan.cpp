// No factoring, large exponentiation or primality routine. Compute the parity
// of the square and its negative. The output is symmetric about N/2.
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <stdexcept>
using U=std::uint64_t;
using Clock=std::chrono::steady_clock;

static void scan(unsigned p){
    if(p<3||p>31||!(p&1))throw std::invalid_argument("odd 3..31");
    const U n=(U(1)<<p)-1,k=n/2;
    std::vector<U> word((k+64)/64);
    auto start=Clock::now();
    U residue=0;
    for(U x=1;x<=k;x++){
        residue+=2*x-1;
        if(residue>=n)residue-=n;
        U slot=std::min(residue,n-residue);
        word[slot>>6]^=U(1)<<(slot&63);
    }
    word[0]&=~U(1); // zero is its own negative and appears twice
    U ones=0;
    for(auto x:word)ones+=2*__builtin_popcountll(x);
    auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start).count();
    std::cout<<p<<','<<n<<','<<k<<','<<ones<<','<<((word[0]>>1)&1)<<','
             <<(ones==n-1)<<','<<word.size()*8<<','<<ns<<std::endl;
}

int main(){
    std::cout<<"p,N,x_rows,survivors,unit_bit,full,bytes,ns\n";
    for(unsigned p:{3u,5u,7u,11u,13u,17u,19u,23u,29u,31u})scan(p);
}
