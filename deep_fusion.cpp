// Fold F_depth without intermediate carries. CRT sums are packed into contiguous
// blocks. No giant matrix of all primes times all coefficients is kept in RAM.
#include "mixed_ntt.hpp"
#include <iomanip>
using Vec=std::vector<Z>;
struct Node {
    Z product;
    Vec v;
    Node(Z p,unsigned tasks):product(std::move(p)),v(tasks){}
};
struct Deep{
    unsigned n,l,d,depth,tasks,chunk;
    Z P=1,cap=0;
    std::vector<Params> params;
    std::vector<I> x;
    std::vector<U> quo;
    std::vector<std::unique_ptr<Node>> stack;
    long long prep=0,arith=0,pack=0,merge=0,finalize=0;
    unsigned pos(unsigned i) const{return (U(i)*n+d-1)>>l;}
    Deep(const std::vector<Params>& data,unsigned s,const Layout& input):
        n(input.n),l(input.l-1),d(input.half),depth(s),tasks(d>=65536?64:1),
        chunk(d/tasks),x(d),quo(d),stack(14){
        if(s<1||s>10||n<25*d||n>46*d||l<3||l>22)throw std::invalid_argument("bad block");
        cap=Z(1)<<((n+d-1)/d+1);
        for(unsigned j=0;j<s;++j)cap=6*d*cap*cap+2;
        for(auto q:data){
            if(q.l!=l||q.n!=n||q.bound||q.p<=(1UL<<59)||q.p>=(1UL<<60)||
               mpz_divisible_ui_p(P.get_mpz_t(),q.p))throw std::invalid_argument("bad field set");
            P*=static_cast<unsigned long>(q.p);
            params.push_back(q);
            if(P>4*cap)break;
        }
        if(P<=4*cap||params.size()>2048)throw std::invalid_argument("insufficient CRT range");
        parallel(tasks,[&](unsigned t){
            for(unsigned i=t*chunk;i<(t+1)*chunk;++i){
                I R=I(input.extra(2*i)?3:1)<<input.width[2*i];
                x[i]=input.digits[2*i]+R*input.digits[2*i+1];
            }
        });
    }
    // Pack scalars in the binary part of the basis, charging 3 or 9 locally.
    template<class F> void block(Z& out,unsigned t,F term){
        unsigned begin=t*chunk,end=begin+chunk,first=pos(begin);
        unsigned words=(pos(end)-first+63)/64+2;
        auto data=mpz_limbs_write(out.get_mpz_t(),words);
        unsigned used=0;
        W acc=0;
        for(unsigned i=begin;i<end;++i){
            unsigned b=pos(i)-first;
            if((b>>6)>used){data[used++]=U(acc);acc>>=64;}
            U v=term(i)*(i==0?1:i<=d/2?3:9);
            acc+=W(v)<<(b&63);
        }
        data[used++]=U(acc);data[used++]=U(acc>>64);
        if(used>words)std::abort();
        while(used&&!data[used-1])--used;
        mpz_limbs_finish(out.get_mpz_t(),used);
    }
    void combine(Node& a,const Node& b){
        parallel(tasks,[&](unsigned t){
            a.v[t]*=b.product;
            mpz_addmul(a.v[t].get_mpz_t(),b.v[t].get_mpz_t(),a.product.get_mpz_t());
        });
        a.product*=b.product;
    }
    void push(std::unique_ptr<Node> node){
        unsigned k=0;
        while(stack[k]){
            combine(*node,*stack[k]);
            stack[k++].reset();
        }
        stack[k]=std::move(node);
    }
    void lane(Params q){
        std::unique_ptr<Exact> ptr;
        std::array<U,10> minus{};
        Constant norm;
        U recip=0,p=q.p;
        prep+=ns([&]{
            ptr=std::make_unique<Exact>(q,true,true);
            Exact& e=*ptr;
            U B=(U(0)-p)%p;
            Z a=P/static_cast<unsigned long>(p);
            U t=e.power(mpz_fdiv_ui(a.get_mpz_t(),p),p-2);
            for(unsigned j=0;j<depth;++j)
                minus[j]=2*e.power(B,p-1-((1u<<(j+1))-1))%p;
            norm.set(W(t)*e.power(B,(1u<<depth)-2)%p,p);
            recip=U((W(1)<<112)/p); // q_i uses 48 fractional bits
        });
        Exact& e=*ptr;
        arith+=ns([&]{
            parallel(tasks,[&](unsigned t){
                for(unsigned i=t*chunk;i<(t+1)*chunk;++i)
                    e.z[i]=e.tw[i].mul(p+x[i],p);
            });
            const unsigned len=d/e.jobs;
            e.outside<false>(len);
            parallel(e.jobs,[&](unsigned t){
                for(unsigned i=t*len;i<(t+1)*len;i+=e.small){
                    e.inside<false>(i);
                    for(unsigned j=i;j<i+e.small;++j){
                        U v=e.z[j];
                        for(unsigned r=0;r<depth;++r)v=e.square(v)+p-minus[r];
                        e.z[j]=v;
                    }
                    e.inside<true>(i);
                }
            });
            e.outside<true>(len);
        });
        auto leaf=std::make_unique<Node>(Z(static_cast<unsigned long>(p)),tasks);
        pack+=ns([&]{
            parallel(tasks,[&](unsigned t){
                block(leaf->v[t],t,[&](unsigned i){
                    U v=norm.mul(e.bw[i].mul(e.z[i],p),p);
                    if(v>=p)v-=p;
                    quo[i]+=U((W(v)*recip)>>64);
                    return v;
                });
            });
            ptr.reset();
        });
        merge+=ns([&]{push(std::move(leaf));});
    }
    Z recover(const Z& N){
        auto sum=std::make_unique<Node>(Z(1),tasks);
        for(auto& node:stack)if(node){
            combine(*sum,*node);node.reset();
        }
        if(sum->product!=P)throw std::logic_error("incomplete CRT");
        parallel(tasks,[&](unsigned t){
            Z correction;
            block(correction,t,[&](unsigned i){return (quo[i]+(1UL<<47))>>48;});
            sum->v[t]-=P*correction;
        });
        Z result=0;
        for(unsigned t=tasks;t--;){
            if(t<tasks-1)result<<=pos((t+1)*chunk)-pos(t*chunk);
            result+=sum->v[t];
        }
        mpz_mod(result.get_mpz_t(),result.get_mpz_t(),N.get_mpz_t());
        return result;
    }
};
int main(int argc,char**argv){
    if(argc!=4)throw std::invalid_argument("deep_fields.csv ordinary_fields.csv depth");
    auto data=parameters(argv[1],true);
    if(data.empty())throw std::invalid_argument("no fields");
    unsigned n=data.front().n,s=std::stoul(argv[3]);
    if(s<1||s>10)throw std::invalid_argument("depth");
    Params q{};
    for(auto row:parameters(argv[2]))if(row.n==n&&row.l==data[0].l+1)q=row;
    if(!q.n)throw std::invalid_argument("need fine layout");
    Exact e(q,true);
    Reference start(n);start.x=345946302;
    for(unsigned i=0;i<18;++i)start.step();
    e.load(start.x);
    for(unsigned i=18;i<128-s;++i)e.step();
    Z out;
    long long prep,arith,pack,merge,finish;
    unsigned cnt,bits;
    long long elapsed=ns([&]{
        Deep block(data,s,e);
        cnt=block.params.size();bits=mpz_sizeinbase(block.P.get_mpz_t(),2);
        unsigned j=0;
        for(auto row:block.params){
            block.lane(row);
            if(n>1000000&&++j%128==0)std::cerr<<"processed "<<j<<" of "<<cnt<<std::endl;
        }
        finish=ns([&]{out=block.recover(e.N);});
        prep=block.prep;arith=block.arith;pack=block.pack;merge=block.merge;
    });
    long long control=ns([&]{for(unsigned i=0;i<s;++i)e.step();});
    if(e.residue()!=out)throw std::logic_error("deep mismatch");
    if(!mpz_out_raw(stdout,out.get_mpz_t()))throw std::runtime_error("write failed");
    std::cerr<<"RESULT,"<<n<<','<<q.l-1<<','<<s<<','<<cnt<<','<<bits<<','<<prep<<','<<arith
             <<','<<pack<<','<<merge<<','<<finish<<','<<elapsed<<','<<control<<','
             <<mpz_get_ui(out.get_mpz_t())<<",match"<<std::endl;
}
