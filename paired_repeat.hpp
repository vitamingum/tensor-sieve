#pragma once
namespace width {
static void balanced(){
    constexpr U h=137000691,j=9;
    const Z t=Z(j)<<h,lo=t-1,up=t+1,c=(Z(81)<<(2*h))-1;
    const Z A("-8483805110"),B("10604499373");
    auto seed=[&](const Z& m)->Z{
        Z inv;
        if(!mpz_invert(inv.get_mpz_t(),m.get_mpz_t(),B.get_mpz_t()))
            throw std::runtime_error("inverse");
        Z lift=(-A*inv)%B;
        return (A+lift*m)/B;
    };
    Z joint=seed(c),left=seed(lo),right=seed(up);
    Z a=lucas11(j,lo),b,tmp,hi,top,q,r;
    mpz_ui_pow_ui(b.get_mpz_t(),13,j);
    // Time the same numbered steps for all four approaches. Initial
    // LLR and Proth values are small so advance all methods past startup.
    for(U i=0;i<24;i++){
        advance<-1,2>(a,lo,j,h,true,tmp,hi,top);
        advance<1,0>(b,up,j,h,true,tmp,hi,top);
    }
    Z packed=fuse(a,b,t,h,j);
    // Use the fourth-step checkpoint for the tensor, after verifying the
    // rational relation. Continue to step 24 below using actual residues.
    Z num=A,den=B;
    for(U i=0;i<4;i++){
        advance<-1,2>(joint,c,j*j,2*h,true,tmp,hi,top);
        num=num*num-2*den*den;
        den=den*den;
    }
    if((joint*den-num)%c!=0)throw std::runtime_error("checkpoint");
    for(U i=4;i<24;i++)advance<-1,2>(joint,c,j*j,2*h,true,tmp,hi,top);
    project(joint,t,h,j,left,right);
    const char* lbl[]={"joint_fold","split_fold","llr_proth_fold","llr_proth_crt"};
    // Balanced Latin square. Each method occupies every position and follows
    // each other method once per group of four rounds.
    constexpr U order[]={0,1,3,2};
    std::cout<<"round,position,method,elapsed_ns,bits1,bits2,projected_equal\n";
    for(U i=0;i<16;i++){
        std::array<long long,4> ns{};
        std::array<U,4> aa={bitcount(joint),bitcount(left),bitcount(a),bitcount(packed)};
        std::array<U,4> bb={0,bitcount(right),bitcount(b),0};
        for(U pos=0;pos<4;pos++){
            U m=(i+order[pos])%4;
            auto start=Clock::now();
            switch(m){
                case 0:advance<-1,2>(joint,c,81,2*h,true,tmp,hi,top);break;
                case 1:
                    advance<-1,2>(left,lo,j,h,true,tmp,hi,top);
                    advance<1,2>(right,up,j,h,true,tmp,hi,top);
                    break;
                case 2:
                    advance<-1,2>(a,lo,j,h,true,tmp,hi,top);
                    advance<1,0>(b,up,j,h,true,tmp,hi,top);
                    break;
                case 3:fused_step(packed,c,up,81,2*h,tmp,hi,top);break;
            }
            ns[m]=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start).count();
        }
        project(joint,t,h,j,q,r);
        if(q!=left || r!=right)throw std::runtime_error("tensor projection");
        project(packed,t,h,j,q,r);
        if(q!=a || r!=b)throw std::runtime_error("LLR/Proth projection");
        for(U pos=0;pos<4;pos++){
            U m=(i+order[pos])%4;
            std::cout<<i+25<<','<<pos+1<<','<<lbl[m]<<','<<ns[m]<<','<<aa[m]<<','<<bb[m]<<",yes\n";
        }
        std::cout.flush();
    }
}
}
