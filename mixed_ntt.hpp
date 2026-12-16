// Finite weighted convolution with no floating point operations in the kernel.
// The field certificate is checked separately by weight_fields.py.
#pragma once
#include "mixed_radix.hpp"
struct Constant{
    U value,ratio;
    void set(U a,U p){value=a;ratio=(W(a)<<64)/p;}
    U mul(U x,U p)const{
        U q=U((W(x)*ratio)>>64);
        return x*value-q*p; // result in [0,2p), for 0<=x<2^64
    }
};
struct Exact:Layout{
    U p,inv,limit;
    unsigned jobs,small;
    std::vector<U> z;
    std::vector<Constant> tw,bw,roots,rev;
    std::vector<I> carries;
    U power(U a,U b)const{
        U x=1;
        for(;b;b>>=1){
            if(b&1)x=W(x)*a%p;
            a=W(a)*a%p;
        }
        return x;
    }
    Exact(Params q,bool threaded,bool wide=false,bool paired=false):Layout(q,paired),p(q.p),limit(q.bound),
        jobs(threaded && D>=(1<<16)?(D>=(1<<21)?128:32):1),small(std::min(65536u,D/jobs)),
        z(D),tw(D),bw(D),roots(half),rev(half),carries(jobs){
        if((wide&&(n<25*D||n>46*D))||(!wide&&n>24*D))throw std::invalid_argument("wrong transform width");
        if(wide && paired)throw std::invalid_argument("no paired CRT layout");
        W expected=wide?0:6*W(D+(paired?32:16))*(U(1)<<(2*((n+D-1)/D)-2));
        if(!wide&&!paired&&2*expected>=p)
            expected=6*W(D+3*(n%D)+64)*(U(1)<<(2*(n/D)-2));
        if(p<3||p>=1UL<<60||limit!=expected||W(2)*limit>=p||power(q.root,half)!=p-1||
           power(q.twist,D)!=W(paired?81:9)*power(2,n)%p)
            throw std::invalid_argument("bad field or range");
        inv=(3*p)^2;
        for(int i=0;i<4;i++)inv*=2-p*inv;
        if(p*inv!=1)throw std::invalid_argument("non-odd");
        U B=(U(0)-p)%p;
        U rinv=power(q.twist,p-2);
        U factor=W(B)*power(D,p-2)%p;
        std::array<Constant,4> update,reverse;
        for(unsigned j=0;j<4;++j){
            U step=(U(1)<<((n>>l)+(j&1)))*(j>=2?3:1);
            U m=W(step)*rinv%p;
            update[j].set(m,p);
            reverse[j].set(power(m,p-2),p);
        }
        // Independent blocks of weights; all weight formulas are in F_p.
        parallel(jobs,[&](unsigned ix){
            unsigned start=ix*(D/jobs);
            U f=W(power(2,offset(start)))*power(3,(start+span-1)/span)%p;
            f=W(f)*power(rinv,start)%p;
            U b=W(factor)*power(f,p-2)%p;
            for(unsigned i=start;i<start+D/jobs;++i){
                tw[i].set(f,p);bw[i].set(b,p);
                unsigned j=(width[i]-(n>>l))+2*extra(i);
                f=update[j].mul(f,p);if(f>=p)f-=p;
                b=reverse[j].mul(b,p);if(b>=p)b-=p;
            }
        });
        roots[0].set(1,p);rev[0].set(1,p);
        for(unsigned s=1;s<half;s*=2){
            Constant m,r;
            U h=power(q.root,D/(4*s));
            m.set(h,p);r.set(power(h,p-2),p);
            parallel(s<(1<<15)?1:jobs,[&](unsigned t){
                unsigned slice=s<(1<<15)?s:s/jobs;
                for(unsigned i=t*slice;i<(t+1)*slice;++i){
                    U x=m.mul(roots[i].value,p),y=r.mul(rev[i].value,p);
                    roots[i+s].set(x>=p?x-p:x,p);
                    rev[i+s].set(y>=p?y-p:y,p);
                }
            });
        }
    }
    // m is the half-length of the butterfly group.
    template<bool inverse> void layer(unsigned begin,unsigned end,unsigned m){
        unsigned i=begin;
        while(i<end){
            unsigned block=i/m;
            unsigned j=i+block*m;
            unsigned last=std::min((block+1)*m,end);
            Constant w=inverse?rev[block]:roots[block];
            for(;i<last;++i,++j){
                U x=z[j],y=z[j+m];
                if constexpr(inverse){
                    U sum=x+y;
                    z[j]=sum>=4*p?sum-4*p:sum;
                    z[j+m]=w.mul(x+4*p-y,p);
                }else{
                    if(x>=2*p)x-=2*p;
                    U t=w.mul(y,p);
                    z[j]=x+t;z[j+m]=x+2*p-t;
                }
            }
        }
    }
    template<bool inverse> inline void bf(U& a,U& b,const Constant w)const{
        U x=a,y=b;
        if constexpr(inverse){
            U sum=x+y;
            a=sum>=4*p?sum-4*p:sum;
            b=w.mul(x+4*p-y,p);
        }else{
            if(x>=2*p)x-=2*p;
            U t=w.mul(y,p);
            a=x+t;b=x+2*p-t;
        }
    }
    // m is the lowest half-length. Two radix-two layers, only one memory pass.
    template<bool inverse> void layer4(unsigned begin,unsigned end,unsigned m){
        unsigned i=begin;
        auto table=inverse?rev.data():roots.data();
        while(i<end){
            unsigned block=i/m;
            unsigned j=i+block*(3*m);
            unsigned last=std::min((block+1)*m,end);
            const Constant v=table[block],w=table[2*block],s=table[2*block+1];
            for(;i<last;++i,++j){
                U a=z[j],b=z[j+m],c=z[j+2*m],d=z[j+3*m];
                if constexpr(inverse){
                    bf<true>(a,b,w);bf<true>(c,d,s);
                    bf<true>(a,c,v);bf<true>(b,d,v);
                }else{
                    bf<false>(a,c,v);bf<false>(b,d,v);
                    bf<false>(a,b,w);bf<false>(c,d,s);
                }
                z[j]=a;z[j+m]=b;z[j+2*m]=c;z[j+3*m]=d;
            }
        }
    }
    template<bool inverse> void outside(unsigned chunk){
        auto single=[&]{parallel(jobs,[&](unsigned t){layer<inverse>(t*chunk/2,(t+1)*chunk/2,half);});};
        bool odd=(__builtin_ctz(D/small)&1);
        if(odd&&!inverse)single();
        for(unsigned a=1;a<D/small/2;a*=4){
            unsigned m=inverse?a*small:D/((odd?8:4)*a);
            parallel(jobs,[&](unsigned t){layer4<inverse>(t*chunk/4,(t+1)*chunk/4,m);});
        }
        if(odd&&inverse)single();
    }
    template<bool inverse> void inside(unsigned i){
        bool odd=(__builtin_ctz(small)&1);
        auto single=[&]{layer<inverse>(i/2,(i+small)/2,small/2);};
        if(odd&&!inverse)single();
        for(unsigned a=1;a<small/2;a*=4){
            unsigned m=inverse?a:small/((odd?8:4)*a);
            layer4<inverse>(i/4,(i+small)/4,m);
        }
        if(odd&&inverse)single();
    }
    U square(U x)const{
        W t=W(x)*x;
        U a=t>>64,b=(W(U(t)*inv)*p)>>64;
        return a>=b?a-b:a+p-b;
    }
    void step(){
        if(!limit)throw std::logic_error("wide fields require reconstruction");
        unsigned chunk=D/jobs;
        parallel(jobs,[&](unsigned t){
            for(unsigned i=t*chunk;i<(t+1)*chunk;++i)
                z[i]=tw[i].mul(p+I(digits[i]),p);
        });
        outside<false>(chunk);
        parallel(jobs,[&](unsigned t){
            for(unsigned i=t*chunk;i<(t+1)*chunk;i+=small){
                inside<false>(i);
                for(unsigned j=i;j<i+small;++j)z[j]=square(z[j]);
                inside<true>(i);
            }
        });
        outside<true>(chunk);
        parallel(jobs,[&](unsigned t){
            I carry=t?0:-2;
            for(unsigned i=t*chunk;i<(t+1)*chunk;++i){
                U c=bw[i].mul(z[i],p);
                if(c>=p)c-=p;
                I v=c>p/2?I(c)-I(p):I(c);
                if(v>I(limit)||v< -I(limit))std::abort();
                carry=set(i,v+carry);
            }
            carries[t]=carry;
        });
        for(unsigned t=0;t<jobs;++t)propagate((t+1)*chunk,carries[t]);
    }
};
