// Export the first doubly surviving pair in results/paired_screen.csv.
// No full primality run. Reparse both decimal files and check the seed.
#include <gmpxx.h>
#include <filesystem>
#include <chrono>
#include <fstream>
#include <iostream>
#include <string>
#include <stdexcept>
using Z=mpz_class;

int main(int argc,char** argv){
    try{
        if(argc!=2)throw std::runtime_error("give an output directory");
        const unsigned long k=22833448,h=6*k+3;
        const Z a("-8483805110"),b("10604499373");
        std::filesystem::path dir(argv[1]);
        std::filesystem::create_directories(dir);
        Z t=Z(9)<<h;
        Z c=(Z(81)<<(2*h))-1;
        // w = (a + lift*c)/b is the actual shared seed modulo c.
        Z inv;
        if(!mpz_invert(inv.get_mpz_t(),c.get_mpz_t(),b.get_mpz_t()))
            throw std::runtime_error("unexpected denominator");
        Z lift=((-a)*inv)%b;
        Z w=(a+lift*c)/b;
        if(w<0 || w>=c || w*b-a!=lift*c)throw std::runtime_error("bad lift");
        // Four full product-width steps, independently checked with small
        // rational numerators and denominators. Save a compact exact checkpoint.
        constexpr unsigned done=4;
        Z num=a,den=b,checkpoint=lift,tmp;
        auto begin=std::chrono::steady_clock::now();
        for(unsigned i=0;i<done;i++){
            tmp=w*w-2;
            mpz_mod(w.get_mpz_t(),tmp.get_mpz_t(),c.get_mpz_t());
            num=num*num-2*den*den;
            den=den*den;
            tmp=w*den-num;
            checkpoint=tmp/c;
            if(checkpoint*c!=tmp)throw std::runtime_error("checkpoint mismatch");
        }
        auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now()-begin).count();
        std::string digits=t.get_str();
        if(digits.back()!='2')throw std::runtime_error("center last digit");
        for(int sign:{-1,1}){
            auto path=dir/(sign<0?"lower.txt":"upper.txt");
            digits.back()=char('2'+sign);
            {
                std::ofstream out(path);
                out<<digits<<'\n';
                out.close();
                if(!out)throw std::runtime_error("writing decimal candidate");
            }
            std::ifstream in(path);
            Z parsed;
            if(!(in>>parsed) || parsed!=t+sign)throw std::runtime_error("decimal round trip");
        }
        std::cout<<"k,h,j,decimal_digits_each,seed_numerator,seed_denominator,lift,check_steps,completed_steps,status,checkpoint_num,checkpoint_den,checkpoint_lift,steps_and_check_ns\n"
                 <<k<<','<<h<<",9,"<<digits.size()<<','<<a<<','<<b<<','<<lift<<','<<h-2<<','<<done<<",unclassified,"
                 <<num<<','<<den<<','<<checkpoint<<','<<ns<<'\n';
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
