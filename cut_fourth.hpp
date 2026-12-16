#pragma once
#include "endpoint.hpp"
// The adjoint linear functional reads the carry through the *last* boundary.
// The data never pass through an inverse transform on this path.
static Z as_mp(W x){return (Z(static_cast<unsigned long>(x>>64))<<64)+static_cast<unsigned long>(x);}
struct Adjoint {
    Exact& e;
    std::vector<Constant> dot;
    U minus,root_over_N;
    explicit Adjoint(Exact& e,Params q):e(e),dot(e.D){
        U p=e.p,D=e.D;
        U B=(U(0)-p)%p;
        U M=9*e.power(2,e.n)%p;
        if(M==1)throw std::invalid_argument("cannot invert modulus");
        U invN=e.power((M+p-1)%p,p-2);
        root_over_N=W(3*e.power(2,(e.n+1)/2)%p)*invN%p;
        minus=2*e.power(B,p-2)%p;
        U scale=(W(e.power(B,3))*e.power(D,p-2)%p)*invN%p;
        Constant next;
        next.set(e.power(q.twist,p-2),p);
        unsigned chunk=D/e.jobs;
        parallel(e.jobs,[&](unsigned j){
            U v=W(scale)*e.power(q.twist,D-j*chunk)%p;
            for(unsigned i=j*chunk;i<(j+1)*chunk;++i){
                e.z[i]=i?v:scale;
                v=next.mul(v,p);
            }
        });
        e.outside<false>(chunk);
        parallel(e.jobs,[&](unsigned j){
            for(unsigned k=j*chunk;k<(j+1)*chunk;k+=e.small){
                e.inside<false>(k);
                for(unsigned i=k;i<k+e.small;++i){
                    U v=e.z[i];if(v>=2*p)v-=2*p;
                    dot[i].set(v>=p?v-p:v,p);
                }
            }
        });
    }
    U project(const std::vector<int32_t>& d){
        U p=e.p;
        unsigned chunk=e.D/e.jobs;
        std::array<W,128> sums{};
        parallel(e.jobs,[&](unsigned j){
            for(unsigned i=j*chunk;i<(j+1)*chunk;++i)
                e.z[i]=e.tw[i].mul(p+I(d[i]),p);
        });
        e.outside<false>(chunk);
        parallel(e.jobs,[&](unsigned j){
            W sum=0;
            for(unsigned k=j*chunk;k<(j+1)*chunk;k+=e.small){
                e.inside<false>(k);
                for(unsigned i=k;i<k+e.small;++i){
                    U v=e.square(e.z[i])+p-minus;
                    sum+=dot[i].mul(e.square(v),p);
                }
            }
            sums[j]=sum;
        });
        W total=0;for(auto x:sums)total+=x;
        return (total+2*p-2*e.power((9*e.power(2,e.n)+p-1)%p,p-2))%p;
    }
};
struct Gate4{
    Exact& a;
    Exact b;
    Adjoint u,v;
    U crt;
    W P;
    std::vector<unsigned char> wt;
    Gate4(Exact& x,Params p,Params q):a(x),b(q,true),u(a,p),v(b,q),wt(x.D){
        if(a.n!=b.n||a.l!=b.l||a.p!=p.p||p.p==q.p||a.p>=2*b.p||!(a.n%2)||a.l>23)
            throw std::invalid_argument("bad pair");
        P=W(a.p)*b.p;
        crt=b.power(a.p%b.p,b.p-2);
        // Convex chord bounds on [0,1/2] and [1/2,1], all with integer numerators.
        // sqrt(2) < 1.415, sqrt(3) < 1.733. Store ceil(32 * upper weight).
        unsigned D=a.D;
        parallel(a.jobs,[&](unsigned j){
            for(unsigned i=j*(D/a.jobs);i<(j+1)*(D/a.jobs);++i){
                U s=(-a.n*i)&(D-1),t=(-2*i)&(D-1);
                auto chord=[&](U v,U middle,U end){
                    return 2*v<=D?1000*U(D)+2*v*(middle-1000):
                                   middle*D+(2*v-D)*(end-middle);
                };
                W num=32*W(chord(s,1415,2000))*chord(t,1733,3000);
                W den=W(1000000)*D*D;
                wt[i]=(num+den-1)/den;
            }
        });
    }
    Z cap()const{
        std::array<W,128> l1{},l2{};
        unsigned chunk=a.D/a.jobs;
        parallel(a.jobs,[&](unsigned j){
            W x=0,y=0;
            for(unsigned i=j*chunk;i<(j+1)*chunk;++i){
                U m=U(std::abs(a.digits[i]))*wt[i];
                x+=m;y+=W(m)*m;
            }
            l1[j]=x;l2[j]=y;
        });
        W s=0,t=0;
        for(unsigned j=0;j<a.jobs;++j){s+=l1[j];t+=l2[j];}
        const Z X=as_mp(s),E=as_mp(t);
        const Z den=((Z(1)<<(a.n/a.D))-1)<<20;
        return E*(X*X+4096)/den+2;
    }
    W lift(U x,U y)const{
        U k=W(2*b.p+y-x)*crt%b.p;
        return x+W(a.p)*k;
    }
    struct Result{
        bool pass;
        Z distance,bound;
        long long estimate,transforms;
    };
    // Adjoint::project leaves the forward transform intact. Complete one ordinary
    // square without redoing the forward pass, then try the two-step filter.
    void reuse_square(){
        unsigned chunk=a.D/a.jobs;
        parallel(a.jobs,[&](unsigned j){
            for(unsigned i=j*chunk;i<(j+1)*chunk;i+=a.small){
                for(unsigned k=i;k<i+a.small;++k)a.z[k]=a.square(a.z[k]);
                a.inside<true>(i);
            }
        });
        a.outside<true>(chunk);
        parallel(a.jobs,[&](unsigned j){
            I carry=j?0:-2;
            for(unsigned i=j*chunk;i<(j+1)*chunk;++i){
                U c=a.bw[i].mul(a.z[i],a.p);
                if(c>=a.p)c-=a.p;
                I t=c>a.p/2?I(c)-I(a.p):I(c);
                if(t>I(a.limit)||t< -I(a.limit))std::abort();
                carry=a.set(i,t+carry);
            }
            a.carries[j]=carry;
        });
        for(unsigned j=0;j<a.jobs;++j)a.propagate((j+1)*chunk,a.carries[j]);
    }
    Result test(){
        Result ans{};
        ans.estimate=ns([&]{ans.bound=cap();});
        U x=0,y=0;
        ans.transforms=ns([&]{x=u.project(a.digits);y=v.project(a.digits);});
        W plus=lift((x+u.root_over_N)%a.p,(y+v.root_over_N)%b.p);
        W minus=lift((x+a.p-u.root_over_N)%a.p,(y+b.p-v.root_over_N)%b.p);
        ans.distance=as_mp(std::min({plus,minus,P-plus,P-minus}));
        ans.pass=ans.distance<=ans.bound;
        return ans;
    }
};
