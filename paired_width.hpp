// Per-round arithmetic only. Use the actual two neighbors of 9*2^137000691.
// For each recurrence compare full residues after plain and folded reduction.
#pragma once
namespace width {
using namespace timing;
static U bitcount(const Z& x){return mpz_sizeinbase(x.get_mpz_t(),2);}

template<int sign,int sub>
static void advance(Z& v,const Z& mod,U d,U shift,bool fast,Z& y,Z& hi,Z& top){
    if(fast)folded_step<sign,sub>(v,mod,d,shift,y,hi,top);
    else{
        y=v*v;
        if constexpr(sub)y-=sub;
        mpz_mod(v.get_mpz_t(),y.get_mpz_t(),mod.get_mpz_t());
    }
}

struct Values {Z a,b;};

static void measure(){
    constexpr U h=137000691,j=9;
    const Z t=Z(j)<<h,lo=t-1,up=t+1,c=(Z(81)<<(2*h))-1;
    const Z A("-8483805110"),B("10604499373");
    auto seed=[&](const Z& m)->Z{
        Z inverse;
        if(!mpz_invert(inverse.get_mpz_t(),m.get_mpz_t(),B.get_mpz_t()))
            throw std::runtime_error("inverse");
        Z lift=(-A*inverse)%B;
        return (A+lift*m)/B;
    };
    Values shared{seed(c),0},separate{seed(lo),seed(up)},specialized_pair{lucas11(j,lo),0};
    mpz_ui_pow_ui(specialized_pair.b.get_mpz_t(),13,j);
    Z tmp,hi,top;
    // The conventional seeds start very small. Advance to full-width states
    // before timing. This is outside all six timed regions.
    for(U i=0;i<24;i++){
        advance<-1,2>(specialized_pair.a,lo,9,h,true,tmp,hi,top);
        advance<1,0>(specialized_pair.b,up,9,h,true,tmp,hi,top);
    }
    std::cout<<"round,method,elapsed_ns,lower_or_joint_bits,upper_bits,round_id,checks\n";
    for(U rep=0;rep<4;rep++){
        std::array<Values*,3> states={&shared,&separate,&specialized_pair};
        for(U pos=0;pos<3;pos++){
            U which=(pos+rep)%3;
            Values& state=*states[which];
            auto ba=bitcount(state.a),bb=which==0?0:bitcount(state.b);
            if(ba+64<(which==0?2*h:h) || (which && bb+64<h))
                throw std::runtime_error("narrow input");
            Values copy=state;
            std::array<long long,2> elapsed{};
            for(U r=0;r<=1;r++){
                bool fast=(r+rep+which)%2!=0;
                Values& x=fast?state:copy;
                auto start=Clock::now();
                if(which==0)advance<-1,2>(x.a,c,81,2*h,fast,tmp,hi,top);
                else{
                    advance<-1,2>(x.a,lo,j,h,fast,tmp,hi,top);
                    if(which==1)advance<1,2>(x.b,up,j,h,fast,tmp,hi,top);
                    else advance<1,0>(x.b,up,j,h,fast,tmp,hi,top);
                }
                elapsed[fast]=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start).count();
            }
            if(copy.a!=state.a || copy.b!=state.b)throw std::runtime_error("full-width mismatch");
            for(U f=0;f<2;f++){
                const char* label=which==0?"joint":which==1?"split":"llr_proth";
                std::cout<<rep+1<<','<<label<<(f?"_fold":"_plain")<<','<<elapsed[f]<<','
                         <<ba<<','<<bb<<','<<rep+1+(which==2?24:0)<<",equal"<<std::endl;
            }
        }
        // Project C residues to each component using t = +/-1 (mod t-/+1).
        Z q,r;
        mpz_tdiv_qr(q.get_mpz_t(),r.get_mpz_t(),shared.a.get_mpz_t(),t.get_mpz_t());
        if(residue(r+q,lo)!=separate.a || residue(r-q,up)!=separate.b)
            throw std::runtime_error("CRT mismatch");
    }
}
}
