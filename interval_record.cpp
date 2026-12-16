// Compare two actual survivor pairs with their four-neighbor product.
// Each timer includes squaring and reduction. Checks are outside the timer.
#include <gmpxx.h>
#include <chrono>
#include <iostream>
#include <stdexcept>
#include <array>
#include <string>
using Z=mpz_class;
using U=unsigned long;
using Clock=std::chrono::steady_clock;
static U bits(const Z& x){return mpz_sizeinbase(x.get_mpz_t(),2);}
static Z start(const Z& m){
    const Z a("-8483805110"),b("10604499373");
    Z inv;
    if(!mpz_invert(inv.get_mpz_t(),m.get_mpz_t(),b.get_mpz_t()))throw std::runtime_error("seed");
    Z lift=(-a*inv)%b;
    return (a+lift*m)/b;
}
struct Fold {
    U p,d,n,m;
    Z modulus,tmp,q,top;
    Fold(U a,U b=0):p(a+b),d(b?6561:81),n(a),m(b),modulus(Z(d)<<p){
        if(m){modulus-=(Z(81)<<n);modulus-=(Z(81)<<m);modulus+=1;}
        else modulus-=1;
    }
    // For the double product, d*2^p = 81*(2^n+2^m)-1 mod modulus.
    // The single pair uses d*2^p = 1. Both substitutions strictly
    // decrease the nonnegative input whenever the quotient is positive.
    void reduce(Z& x,const Z& input){
        const Z* y=&input;
        for(;;){
            mpz_fdiv_q_2exp(q.get_mpz_t(),y->get_mpz_t(),p);
            const U r=mpz_tdiv_q_ui(q.get_mpz_t(),q.get_mpz_t(),d);
            if(q==0){
                if(y!=&x)x=*y;
                if(x>=modulus)x-=modulus;
                return;
            }
            mpz_fdiv_r_2exp(x.get_mpz_t(),y->get_mpz_t(),p);
            top=r;top<<=p;
            x+=top;
            if(m){
                x-=q;
                q*=81;
                mpz_mul_2exp(top.get_mpz_t(),q.get_mpz_t(),n);x+=top;
                mpz_mul_2exp(top.get_mpz_t(),q.get_mpz_t(),m);x+=top;
            }else{
                x+=q;
                if(x<2*modulus){if(x>=modulus)x-=modulus;return;}
            }
            y=&x;
        }
    }
    void step(Z& x){
        tmp=x*x;
        reduce(x,tmp);
        x-=2;
        if(x<0)x+=modulus;
    }
};
static void test(){
    for(U k: {1UL,4UL,100UL,2048UL}){
        U a=2*(6*k+3),b=a+12;
        Fold f(a),g(b),h(a,b);
        if(f.modulus*g.modulus!=h.modulus)throw std::runtime_error("product");
        for(auto z:{&f,&g,&h}){
            Z x=start(z->modulus);
            for(U i=0;i<40;i++){
                if(i==0)x=0;
                if(i==1)x=1;
                if(i==2)x=z->modulus-1;
                if(i==3)x=start(z->modulus);
                Z check=(x*x+z->modulus-2)%z->modulus;
                z->step(x);
                if(x!=check)throw std::runtime_error("small");
            }
        }
    }
}
int main(int argc,char** argv){
    test();
    if(argc==1){std::cout<<"ok\n";return 0;}
    if(argc!=2||std::string(argv[1])!="record")return 1;
    constexpr U a=2*137000691UL,b=2*137001051UL;
    Fold f(a),g(b),h(a,b);
    Z left=start(f.modulus),right=start(g.modulus),combined=start(h.modulus),r;
    std::cout<<"round,first,first_pair_bits,second_pair_bits,product_bits,first_pair_ns,second_pair_ns,combined_ns,check\n";
    for(U i=0;i<=8;i++){
        U ba=bits(left),bb=bits(right),bc=bits(combined);
        if(ba+64<a||bb+64<b||bc+64<a+b)throw std::runtime_error("narrow");
        std::array<long long,3> times;
        for(U j=0;j<3;j++){
            U method=i%2?j:2-j;
            auto t=Clock::now();
            if(method==0)f.step(left);
            if(method==1)g.step(right);
            if(method==2)h.step(combined);
            times[method]=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-t).count();
        }
        f.reduce(r,combined);if(r!=left)throw std::runtime_error("left");
        g.reduce(r,combined);if(r!=right)throw std::runtime_error("right");
        if(combined<0||combined>=h.modulus)throw std::runtime_error("range");
        // One independent division check on a full-size product residue.
        if(i==0){
            Z initial=start(h.modulus);
            if((initial*initial-2)%h.modulus!=combined)throw std::runtime_error("division");
        }
        if(i)std::cout<<i+1<<','<<(i%2?"separate":"combined")<<','<<ba<<','<<bb<<','<<bc<<','
            <<times[0]<<','<<times[1]<<','<<times[2]<<",equal"<<std::endl;
    }
}
