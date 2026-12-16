// Exact evaluation of the uncarried tensor over one certified auxiliary field.
// The candidate ring and this field are different rings.
#include "mixed_radix.hpp"

struct Field {
    U p,inv,one,r2;
    explicit Field(U m):p(m),inv((3*m)^2),one((U(0)-p)%p),r2(W(one)*one%p){
        for(int i=0;i<4;i++)inv*=2-p*inv;
        if(p>=1UL<<60||p*inv!=1)throw std::invalid_argument("Montgomery parameters");
    }
    U mul(U x,U y)const{
        W t=W(x)*y;
        U a=t>>64,b=W(U(t)*inv)*p>>64;
        return a>=b?a-b:a+p-b;
    }
    U encode(U a)const{return mul(a,r2);}
    U add(U a,U b)const{return a+b>=p?a+b-p:a+b;}
    U sub(U a,U b)const{return a>=b?a-b:a+p-b;}
    U power(U a,U e)const{
        U x=one;
        for(;e;e>>=1,a=mul(a,a))if(e&1)x=mul(x,a);
        return x;
    }
    U direct(U x,unsigned j)const{
        for(unsigned i=0;i<j;++i)x=sub(mul(x,x),2*one%p);
        return x;
    }
    // V_{2k}, V_{2k+1}, V_{2k+2} from V_k, V_{k+1}.
    U jump(U x,W e,unsigned bits)const{
        U two=add(one,one),a=two,b=x;
        for(unsigned i=bits;i--;){
            U m=sub(mul(a,b),x);
            if((e>>i)&1){b=sub(mul(b,b),two);a=m;}
            else{a=sub(mul(a,a),two);b=m;}
        }
        return a;
    }
};
struct Stats{U det=0,sum=0,carry=0,zeros=0,check=0;};
static void run(Params q,U seed,unsigned j,bool replay){
    Field f(q.p);
    const unsigned D=1u<<q.l,jobs=std::min(D,128u),block=D/jobs;
    const U p=q.p,root=f.encode(q.root),rho=f.encode(q.twist);
    // Canonical centered two-digit representation shared with the full transform.
    const I R=I(3)<<((q.n+D-1)/D),d1=(I(seed)+R/2)/R,d0=I(seed)-R*d1;
    if(d1>=(I(1)<<(((2*q.n+D-1)/D)-(q.n+D-1)/D-1)))throw std::logic_error("nonlinear seed");
    const U a=f.encode(U(I(p)+d0)%p),b=f.encode(R*d1);
    const U rinv=f.power(rho,p-2),wInv=f.power(root,p-2);
    if(f.power(root,D/2)!=p-f.one||f.power(rho,D)!=f.mul(f.encode(9),f.power(f.encode(2),q.n)))
        throw std::logic_error("wrong root or twist");
    const Z pm=static_cast<unsigned long>(p);
    Z period=(pm*pm-1)/2,r,base=2;
    mpz_powm_ui(r.get_mpz_t(),base.get_mpz_t(),j,period.get_mpz_t());
    W exponent=W(mpz_getlimbn(r.get_mpz_t(),1))<<64|mpz_getlimbn(r.get_mpz_t(),0);
    unsigned bits=mpz_sizeinbase(r.get_mpz_t(),2);
    std::vector<Stats> results(jobs);
    auto evaluate=[&](bool direct){
        parallel(jobs,[&](unsigned t){
            U y=f.mul(f.mul(b,rinv),f.power(root,t*block));
            U z=f.mul(rho,f.power(wInv,t*block));
            U det=f.one,sum=0,zeros=0,check=0;
            // Accumulate sum X_i/(rho*omega^{-i}-1) with one inversion per job.
            U num=0,den=f.one;
            for(unsigned i=0;i<block;i++){
                U x=f.add(a,y);
                U v=direct?f.direct(x,j):f.jump(x,exponent,bits);
                U diff=f.sub(z,f.one);
                num=f.add(f.mul(num,diff),f.mul(v,den));den=f.mul(den,diff);
                sum=f.add(sum,v);det=f.mul(det,v);zeros+=!v;
                check^=v*(U(i)+1+U(t)*block);
                y=f.mul(y,root);z=f.mul(z,wInv);
            }
            if(!den)std::abort();
            results[t]={det,sum,f.mul(num,f.power(den,p-2)),zeros,check};
        });
        Stats total{f.one,0,0,0,0};
        for(auto s:results){
            total.det=f.mul(total.det,s.det);total.sum=f.add(total.sum,s.sum);
            total.carry=f.add(total.carry,s.carry);total.zeros+=s.zeros;total.check^=s.check;
        }
        U scale=f.mul(f.power(f.encode(D),p-2),1);
        total.carry=f.mul(total.carry,scale);total.sum=f.mul(total.sum,scale);total.det=f.mul(total.det,1);
        return total;
    };
    Stats fast{},slow{};
    auto t=ns([&]{fast=evaluate(false);});
    auto control=replay?ns([&]{slow=evaluate(true);}):0;
    if(replay&&(fast.det!=slow.det||fast.sum!=slow.sum||fast.zeros!=slow.zeros||
                fast.carry!=slow.carry||fast.check!=slow.check))throw std::logic_error("direct disagreement");
    std::cout<<q.n<<','<<q.l<<','<<p<<','<<seed<<','<<d0<<','<<R*d1<<','<<j<<','<<r<<','<<bits
             <<','<<fast.det<<','<<fast.sum<<','<<fast.carry<<','<<fast.zeros<<','<<fast.check
             <<','<<t<<','<<control<<std::endl;
}
int main(int argc,char**argv){
    if(argc!=2)return 2;
    std::cout<<"n,l,p,seed,a,b,rung,index,bits,det,mean,carry,zeros,checksum,jump_ns,replay_ns\n";
    for(auto q:parameters(argv[1])){
        if(q.n!=136279843&&q.n!=343&&q.n!=5893&&q.n!=35653&&q.n!=83413)continue;
        for(unsigned j:{2u,128u,q.n/2,q.n-2})
            run(q,345946302,j,j<=128||q.n<=5893);
    }
}
