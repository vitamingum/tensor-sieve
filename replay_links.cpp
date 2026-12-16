// Independent reader for links_proof.csv. Only supports the two archived families.
// No custom reduction, random weights, seed or access to project Python code.
#include <gmpxx.h>
#include <algorithm>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <vector>
#include <string>
using Z=mpz_class;
static int depth(int n,int k){
    if(n<128||n>200000||!((k==7 && n%2==0)||(k==-9 && n%2==1)))
        throw std::invalid_argument("family");
    int b=k==7?3:4;
    for(int r=n/4+1;3*r<=n;++r){
        int M=4*r-n;
        if(M-b<4)continue;
        int L=(M-b)/2-1,J=(r+L-1)/L;
        if(M>=b*std::max(J,2)+3 && (M>=30||(1<<M)>J+1))return r-(k==7?1:2);
    }
    throw std::invalid_argument("no exclusion depth");
}
static int nibble(char ch){
    if(ch>='a' && ch<='f')return ch-'a'+10;
    if(ch>='0' && ch<='9')return ch-'0';
    throw std::invalid_argument("invalid hexadecimal");
}
static int integer(const std::string &text){
    int z=std::stoi(text);
    if(std::to_string(z)!=text)throw std::invalid_argument("bad field");
    return z;
}
static void check(const std::string& row){
    std::istringstream in(row);
    std::string s;
    std::getline(in,s,',');int n=integer(s);
    std::getline(in,s,',');int k=integer(s);
    std::getline(in,s,',');int count=integer(s);
    std::getline(in,s,',');
    int t=depth(n,k);
    Z N=(Z(std::abs(k))<<n)+(k>0?1:-1);
    int w=(mpz_sizeinbase(N.get_mpz_t(),2)+7)/8;
    if(count<1||count>t||count>4096||s.size()!=2ul*w*count)throw std::invalid_argument("wrong size");
    std::vector<unsigned char> tmp(w);
    Z a;
    for(int i=0;i<count;++i){
        for(int j=0;j<w;++j){
            size_t loc=2ul*(i*w+j);
            tmp[j]=(nibble(s[loc])<<4)+nibble(s[loc+1]);
        }
        Z x;
        mpz_import(x.get_mpz_t(),w,-1,1,0,0,tmp.data());
        if(x>=N||(i && x!=a))throw std::runtime_error("broken link");
        int length=t/count+(i<t%count);
        if(k>0){
            Z exponent=Z(1)<<length;
            mpz_powm(a.get_mpz_t(),x.get_mpz_t(),exponent.get_mpz_t(),N.get_mpz_t());
        }else{
            a=x;
            for(int j=0;j<length;++j){
                a=(a*a-2)%N;
                if(a<0)a+=N;
            }
        }
    }
    if((k>0 && a!=N-1)||(k<0 && a!=0))throw std::runtime_error("bad endpoint");
    std::cout<<"verified "<<n<<" "<<k<<" depth "<<t<<std::endl;
}
int main(){
    std::string row;
    try{
        if(!std::getline(std::cin,row)||row.find("n,k,blocks,exact_hex,")!=0)
            throw std::invalid_argument("bad header");
        int count=0;
        while(std::getline(std::cin,row)){check(row);++count;}
        return count?0:1;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
