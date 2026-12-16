// Replay the seeded trace and retain the integer sum of digit squares at each input.
// The two digit choices are exactly the fine and paired inputs used in the trials.
#include "mixed_ntt.hpp"

static Z as_z(W x){
    return (Z(static_cast<unsigned long>(x>>64))<<64)+static_cast<unsigned long>(x);
}
int main(int argc,char**argv){
    if(argc!=2)throw std::invalid_argument("ordinary fields file");
    for(auto q:parameters(argv[1]))if(q.l==23||q.n==343){
        Exact t(q,true);
        t.load(Z(345946302));
        std::cerr<<"step,n,fine_sum,coarse_sum\n";
        std::vector<W> a(t.jobs),b(t.jobs);
        for(unsigned k=0;k<=128;++k){
            parallel(t.jobs,[&](unsigned h){
                W fine=0,coarse=0;
                for(unsigned i=h*t.D/t.jobs;i<(h+1)*t.D/t.jobs;i+=2){
                    I R=I(t.extra(i)?3:1)<<t.width[i];
                    I x=t.digits[i],y=t.digits[i+1],v=x+y*R;
                    fine+=W(x*x)+W(y*y);
                    coarse+=W(v)*W(v);
                }
                a[h]=fine;b[h]=coarse;
            });
            W fine=0,coarse=0;
            for(unsigned i=0;i<t.jobs;++i){fine+=a[i];coarse+=b[i];}
            std::cerr<<k<<','<<t.n<<','<<as_z(fine)<<','<<as_z(coarse)<<'\n';
            if(k<128)t.step();
        }
        Z result=t.residue();
        if(!mpz_out_raw(stdout,result.get_mpz_t()))return 1;
        return 0;
    }
    throw std::invalid_argument("missing layout");
}
