#pragma once
#include "mixed_ntt.hpp"
#include "fourth_guard.hpp"
using Wide=__int128_t;
struct Pair {
    Exact a,b;
    Envelope envelope;
    const W product;
    Constant crt;
    std::vector<Wide> tails;
    struct Fourth {
        U offset;
        Constant restore;
        Fourth(const Exact& e){
            U B=(U(0)-e.p)%e.p;
            offset=2*e.power(B,e.p-2)%e.p;
            restore.set(W(B)*B%e.p,e.p);
        }
    };
    Fourth f,g;
    Pair(Params p,Params q,bool threaded):a(p,threaded),b(q,threaded),envelope(p,q),
        product(W(a.p)*b.p),tails(a.jobs),f(a),g(b){
        if(a.D!=b.D||a.n!=b.n||a.p==b.p||a.p>=2*b.p||b.p>=2*a.p)
            throw std::invalid_argument("incompatible fields");
        crt.set(b.power(a.p%b.p,b.p-2),b.p);
        if(W(a.p)*crt.value%b.p!=1)throw std::logic_error("CRT inverse");
    }
    void lane(Exact& e,const Fourth& plan){
        unsigned chunk=e.D/e.jobs;
        parallel(e.jobs,[&](unsigned t){
            for(unsigned i=t*chunk;i<(t+1)*chunk;++i)
                e.z[i]=e.tw[i].mul(e.p+I(a.digits[i]),e.p);
        });
        e.outside<false>(chunk);
        parallel(e.jobs,[&](unsigned t){
            for(unsigned i=t*chunk;i<(t+1)*chunk;i+=e.small){
                e.inside<false>(i);
                for(unsigned j=i;j<i+e.small;++j){
                    U v=e.square(e.z[j])+e.p-plan.offset;
                    e.z[j]=plan.restore.mul(e.square(v),e.p);
                }
                e.inside<true>(i);
            }
        });
        e.outside<true>(chunk);
    }
    inline Wide emit(unsigned i,Wide x){
        const unsigned w=a.width[i];
        const bool triple=a.extra(i);
        const Wide R=Wide(triple?3:1)<<w;
        Wide carry=(x+(R>>1))>>w;
        if(triple)carry=carry/3-(carry%3<0);
        a.digits[i]=int32_t(x-carry*R);
        return carry;
    }
    inline Wide lift(unsigned i)const{
        U x=a.bw[i].mul(a.z[i],a.p),y=b.bw[i].mul(b.z[i],b.p);
        if(x>=a.p)x-=a.p;
        if(y>=b.p)y-=b.p;
        U k=crt.mul(2*b.p+y-x,b.p);
        if(k>=b.p)k-=b.p;
        W v=W(a.p)*k+x;
        return v>product/2?Wide(v)-Wide(product):Wide(v);
    }
    void finish(){
        const unsigned chunk=a.D/a.jobs;
        parallel(a.jobs,[&](unsigned t){
            Wide carry=t?0:-2;
            for(unsigned i=t*chunk;i<(t+1)*chunk;++i)carry=emit(i,lift(i)+carry);
            tails[t]=carry;
        });
        for(unsigned t=0;t<a.jobs;++t){
            Wide c=tails[t];
            for(unsigned j=0;c;++j){
                if(j>=2*a.D)throw std::logic_error("unresolved pair carry");
                unsigned i=((t+1)*chunk+j)&(a.D-1);
                c=emit(i,c+a.digits[i]);
            }
        }
    }
    struct Stats{
        long long guard=0,work=0,carry=0;
        unsigned fused=0,fallback=0;
        double peak=0;
    };
    void step(Stats& s,bool concurrent){
        double cap;
        s.guard+=ns([&]{cap=envelope.ratio(a.digits);});
        s.peak=std::max(s.peak,cap);
        if(!(cap<1.)){
            ++s.fallback;
            s.work+=ns([&]{a.step();a.step();});
            return;
        }
        ++s.fused;
        s.work+=ns([&]{
            if(concurrent)parallel(2,[&](unsigned t){if(t)lane(b,g);else lane(a,f);});
            else { lane(a,f);lane(b,g); }
        });
        s.carry+=ns([&]{finish();});
    }
};
