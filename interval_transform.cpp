// A different baseline on one lower neighbor at the exact same height.
#include "mixed_ntt.hpp"
int main(){
    auto fields=parameters("results/interval_fields.csv");
    if(fields.size()!=1||fields[0].n!=137000691||fields[0].l!=23)throw std::runtime_error("field");
    auto p=fields[0];
    Reference g(p.n);
    Z A("-8483805110"),B("10604499373"),inv;
    if(!mpz_invert(inv.get_mpz_t(),g.N.get_mpz_t(),B.get_mpz_t()))throw std::runtime_error("seed");
    Z lift=(-A*inv)%B;
    g.x=(A+lift*g.N)/B;
    if((g.x*B-A)%g.N!=0)throw std::runtime_error("seed fraction");
    Exact f(p,true);
    f.load(g.x);
    if(f.residue()!=g.x)throw std::runtime_error("loading");
    for(int j=0;j<8;j++){g.step();f.step();}
    if(f.residue()!=g.x)throw std::runtime_error("GMP comparison");
    std::cout<<"start,end,steps,elapsed_ns,low64,check\n";
    for(int j=0;j<8;j++){
        auto t=ns([&]{for(int i=0;i<64;i++)f.step();});
        Z result=f.residue();
        // One untimed GMP step and transform step from each block end.
        g.x=result;
        g.step();f.step();
        if(f.residue()!=g.x)throw std::runtime_error("block comparison");
        std::cout<<9+j*65<<','<<72+j*65<<",64,"<<t<<','<<mpz_get_ui(result.get_mpz_t())<<",next_step_equal"<<std::endl;
    }
}
