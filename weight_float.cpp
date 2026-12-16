// Matched experimental floating-point control. The field proof does not apply to this kernel.
#include "mixed_radix.hpp"
#include <Accelerate/Accelerate.h>
struct FloatDWT:Layout{
    std::vector<double> re,im,weight,scale;
    FFTSetupD setup;
    double peak=0;
    FloatDWT(Params q):Layout(q),re(half),im(half),weight(D),scale(D),
                       setup(vDSP_create_fftsetupD(l,kFFTRadix2)){
        if(!setup)throw std::runtime_error("bad vDSP plan");
        for(unsigned i=0;i<D;++i){
            // Compute the two ceiling errors with no large floating-point cancellation.
            U u=U(offset(i))*D-U(i)*n;
            U v=U((i+half-1)/half)*D-2*i;
            weight[i]=std::exp2((double(u)+std::log2(3.)*double(v))/D);
            scale[i]=1./(D*weight[i]);
        }
    }
    ~FloatDWT(){vDSP_destroy_fftsetupD(setup);}
    FloatDWT(const FloatDWT&)=delete;
    FloatDWT& operator=(const FloatDWT&)=delete;
    void step(){
        DSPDoubleSplitComplex z{re.data(),im.data()};
        for(unsigned i=0;i<half;++i){
            re[i]=digits[2*i]*weight[2*i];
            im[i]=digits[2*i+1]*weight[2*i+1];
        }
        vDSP_fft_zripD(setup,&z,1,l,FFT_FORWARD);
        // The forward real transform produces twice the DFT.
        re[0]=0.25*re[0]*re[0];
        im[0]=0.25*im[0]*im[0];
        for(unsigned i=1;i<half;++i){
            double a=re[i]*0.5,b=im[i]*0.5;
            re[i]=a*a-b*b;im[i]=2*a*b;
        }
        vDSP_fft_zripD(setup,&z,1,l,FFT_INVERSE);
        I carry=-2;
        for(unsigned i=0;i<D;++i){
            double v=(i%2?im[i/2]:re[i/2])*scale[i];
            if(!(std::abs(v)<0x1p52))throw std::overflow_error("unsafe rounding");
            double a=std::nearbyint(v);
            peak=std::max(peak,std::abs(v-a));
            carry=set(i,I(a)+carry);
        }
        propagate(0,carry);
    }
};
int main(int argc,char**argv){
    if(argc!=2)throw std::invalid_argument("supply fields file");
    std::cout<<"n,logd,steps,rep,gmp_ns,dwt_ns,dwt_total_ns,peak,low64,guard,status\n";
    for(auto q:parameters(argv[1])){
        if(q.l!=23)continue;
        gmp_randclass rng(gmp_randinit_mt);rng.seed(217012+q.n);
        Reference g(q.n);
        for(unsigned rep=0;rep<6;++rep){
            Z x=rng.get_z_range(g.N),actual;
            g.x=x;
            long long ref=0,steps=0,total=0;
            double peak=0;
            for(unsigned j=0;j<2;++j){
                if((rep+j)%2==0)ref=ns([&]{for(int k=0;k<4;++k)g.step();});
                else total=ns([&]{
                    FloatDWT t(q);
                    t.load(x);
                    steps=ns([&]{for(int k=0;k<4;++k)t.step();});
                    actual=t.residue();
                    peak=t.peak;
                });
            }
            std::cout<<q.n<<','<<q.l<<",4,"<<rep<<','<<ref<<','<<steps<<','<<total<<','
                     <<peak<<','<<mpz_get_ui(actual.get_mpz_t())<<','<<(peak<0.25?"pass":"warn")<<','
                     <<(actual==g.x?"match":"mismatch")<<std::endl;
        }
    }
}
