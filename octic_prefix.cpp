#include "octic_fraction.hpp"
static void probe(Params q,int m,Rat start){
    Exact t(q,true);
    auto N=t.N;
    Z x=start.convert(q.n,N,0);
    t.load(x);
    int idx=0;
    for(unsigned s:{8u,11u,14u,16u}){
        while(idx<int(s)){t.step();++idx;}
        Z expected=t.residue();
        for(unsigned jobs:{0u,16u,64u}){
            Rat r=start;
            Z got;
            auto prefix=ns([&]{for(unsigned i=0;i<s;i++)r.step();});
            auto convert=ns([&]{got=r.convert(q.n,N,jobs);});
            if(got!=expected)throw std::logic_error("wrong conversion");
            auto load=ns([&]{t.load(got);});
            if(t.residue()!=expected)throw std::logic_error("reload");
            std::cout<<q.n<<','<<m<<','<<s<<','<<jobs<<','<<mpz_sizeinbase(r.den.get_mpz_t(),2)
                     <<','<<prefix<<','<<convert<<','<<load<<','<<mpz_get_ui(got.get_mpz_t())<<std::endl;
        }
    }
}
int main(int argc,char**argv){
    if(argc!=2)return 2;
    std::cout<<"n,method,steps,jobs,bits,prefix_ns,convert_ns,load_ns,low\n";
    for(auto q:parameters(argv[1]))if(q.n==136279843){
        probe(q,1,{Z("-14723556065195469233742"),Z("10923375902587206152921")});
        probe(q,2,{Z(-3266),Z(19683)});
    }
}
