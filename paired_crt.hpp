#pragma once
// Both established recurrences can share a square too. Mod L the input
// is the LLR trace. Mod U it is the current Proth power. U is 2 mod L
// and 0 mod U, so subtract U after each square.
namespace timing {
static Z fuse(const Z& a,const Z& b,const Z& t,U h,U j){
    Z k=a-b;
    if(k<0)k+=t+1;
    if(mpz_odd_p(k.get_mpz_t()))k+=t+1;
    k>>=1;
    return a+((k*j)<<h)-k;
}
static void project(const Z& x,const Z& t,U h,U j,Z& a,Z& b){
    Z q=x>>h;
    mpz_tdiv_q_ui(q.get_mpz_t(),q.get_mpz_t(),j);
    Z r=x-((q*j)<<h);
    a=r+q;
    b=r-q;
    if(a>=t-1)a-=t-1;
    if(b<0)b+=t+1;
}
static void fused_step(Z& x,const Z& c,const Z& up,U d,U b,Z& tmp,Z& hi,Z& top){
    folded_step<-1,0>(x,c,d,b,tmp,hi,top);
    x-=up;
    if(x<0)x+=c;
}
static unsigned exact_crt(U h,U j){
    Z t=Z(j)<<h,lo=t-1,up=t+1,c=t*t-1,tmp,hi,top;
    Z a=lucas11(j,lo),b=13;
    mpz_powm_ui(b.get_mpz_t(),b.get_mpz_t(),j,up.get_mpz_t());
    Z x=fuse(a,b,t,h,j);
    for(U i=0;i<h-2;i++)fused_step(x,c,up,j*j,2*h,tmp,hi,top);
    project(x,t,h,j,a,b);
    b=residue(b*b,up);
    return unsigned(a==0)|(unsigned(b==t)<<1);
}
}
