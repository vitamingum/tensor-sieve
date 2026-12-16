// Apply a weighted square directly to (9*2^h-1)(9*2^h+1).
#include "mixed_ntt.hpp"
static Params paired(Params q){
    unsigned d=1u<<q.l;
    q.n*=2;
    q.twist=W(q.twist)*q.twist%q.p;
    unsigned width=(q.n+d-1)/d;
    if(width>24)throw std::runtime_error("pair width");
    q.bound=6*U(d+32)*(U(1)<<(2*width-2));
    return q;
}
static void check(){
    gmp_randclass gen(gmp_randinit_mt);
    gen.seed(11441);
    for(auto q:parameters("results/interval_small_fields.csv")){
        Exact f(paired(q),true,false,true);
        for(unsigned i=0;i<8;i++){
            Z v=gen.get_z_range(f.N);
            if(i==0)v=0;
            if(i==1)v=1;
            if(i==2)v=f.N-1;
            f.load(v);
            if(v!=f.residue())throw std::runtime_error("pair load");
            if(i==3||i==4){
                for(unsigned k=0;k<f.D;k++){
                    int m=(f.extra(k)?3:1)<<(f.width[k]-1);
                    f.digits[k]=i==3||k%2?-m:m-1;
                }
                v=f.residue();
            }
            for(unsigned j=0;j<4;j++){
                f.step();v=(v*v+f.N-2)%f.N;
                if(v!=f.residue())throw std::runtime_error("test step");
            }
        }
    }
}
static void reference(Z& x,const Z& n,unsigned shift){
    Z y=x*x,hi=y>>shift;
    unsigned long r=mpz_fdiv_q_ui(hi.get_mpz_t(),hi.get_mpz_t(),81);
    mpz_fdiv_r_2exp(x.get_mpz_t(),y.get_mpz_t(),shift);
    x+=(Z(r)<<shift)+hi-2;
    if(x>=n)x-=n;
    if(x<0)x+=n;
}
static void run(Params q){
    auto a=paired(q);
    Exact f(a,true,false,true);
    Z A("-8483805110"),B("10604499373"),inv;
    if(!mpz_invert(inv.get_mpz_t(),f.N.get_mpz_t(),B.get_mpz_t()))throw std::runtime_error("seed");
    Z lift=(-A*inv)%B,x=(A+lift*f.N)/B;
    f.load(x);
    if(f.residue()!=x || (x*B-A)%f.N!=0)throw std::runtime_error("seed fraction");
    for(int j=0;j<4;j++){reference(x,f.N,a.n);f.step();}
    if(f.residue()!=x)throw std::runtime_error("GMP comparison");
    for(int j=0;j<6;j++){
        auto t=ns([&]{for(int i=0;i<32;i++)f.step();});
        x=f.residue();
        U low=mpz_get_ui(x.get_mpz_t());
        reference(x,f.N,a.n);f.step();
        if(f.residue()!=x)throw std::runtime_error("block comparison");
        std::cout<<q.n<<','<<a.p<<','<<5+j*33<<','<<36+j*33<<",32,"<<t<<','<<low<<",next_step_equal"<<std::endl;
    }
}
int main(int argc,char** argv){
    check();
    if(argc==1){std::cout<<"ok\n";return 0;}
    if(argc!=2||std::string(argv[1])!="record")return 1;
    auto fields=parameters("results/interval_pair_fields.csv");
    if(fields.size()!=4||fields[0].n!=137000691||fields[2].n!=137001051)throw std::runtime_error("heights");
    std::cout<<"h,p,start,end,steps,elapsed_ns,low64,check\n";
    run(fields[0]);run(fields[2]);
}
