// Normal-CDF adapter for BaCSeL (GPL-2.0-or-later, matching the host tool).
// Directed MPFR enclosures for coefficients and their accumulated error.
// This header alone is NOT a full-domain completeness certificate.
#pragma once
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <mpfr.h>

namespace normal_search {
struct Real {
  mpfr_t v;
  explicit Real(mpfr_prec_t p){mpfr_init2(v,p);}
  ~Real(){mpfr_clear(v);}
  Real(const Real&)=delete;
  Real& operator=(const Real&)=delete;
};
struct Interval {
  Real lo,hi;
  explicit Interval(mpfr_prec_t p):lo(p),hi(p){}
  void point(mpfr_srcptr x){mpfr_set(lo.v,x,MPFR_RNDD);mpfr_set(hi.v,x,MPFR_RNDU);}
  void integer(long x){mpfr_set_si(lo.v,x,MPFR_RNDN);mpfr_set_si(hi.v,x,MPFR_RNDN);}
  void copy(const Interval& x){mpfr_set(lo.v,x.lo.v,MPFR_RNDD);mpfr_set(hi.v,x.hi.v,MPFR_RNDU);}
};
inline void fail(const char* message){std::fprintf(stderr,"normal search: %s\n",message);std::abort();}
inline void multiply(Interval& z,const Interval& x,const Interval& y){
  const auto p=mpfr_get_prec(z.lo.v);Real lower(p),upper(p),tmp(p);
  mpfr_mul(lower.v,x.lo.v,y.lo.v,MPFR_RNDD);mpfr_mul(upper.v,x.lo.v,y.lo.v,MPFR_RNDU);
  for(auto a:{x.lo.v,x.hi.v})for(auto b:{y.lo.v,y.hi.v}){
    mpfr_mul(tmp.v,a,b,MPFR_RNDD);if(mpfr_cmp(tmp.v,lower.v)<0)mpfr_set(lower.v,tmp.v,MPFR_RNDN);
    mpfr_mul(tmp.v,a,b,MPFR_RNDU);if(mpfr_cmp(tmp.v,upper.v)>0)mpfr_set(upper.v,tmp.v,MPFR_RNDN);
  }
  mpfr_set(z.lo.v,lower.v,MPFR_RNDD);mpfr_set(z.hi.v,upper.v,MPFR_RNDU);
}
inline void negate(Interval& z,const Interval& x){
  Real t(mpfr_get_prec(z.lo.v));mpfr_neg(t.v,x.hi.v,MPFR_RNDD);
  mpfr_neg(z.hi.v,x.lo.v,MPFR_RNDU);mpfr_set(z.lo.v,t.v,MPFR_RNDN);
}
inline void subtract(Interval& z,const Interval& x,const Interval& y){
  Real t(mpfr_get_prec(z.lo.v));mpfr_sub(t.v,x.lo.v,y.hi.v,MPFR_RNDD);
  mpfr_sub(z.hi.v,x.hi.v,y.lo.v,MPFR_RNDU);mpfr_set(z.lo.v,t.v,MPFR_RNDN);
}
inline void scale(Interval& z,mpfr_srcptr s){
  if(mpfr_sgn(s)<0)fail("expected nonnegative scaling");
  mpfr_mul(z.lo.v,z.lo.v,s,MPFR_RNDD);mpfr_mul(z.hi.v,z.hi.v,s,MPFR_RNDU);
}
inline void hermite(Interval& z,const Interval& x,unsigned n){
  const auto p=mpfr_get_prec(z.lo.v);Interval prev(p),cur(p),next(p),term(p);Real k(p);
  prev.integer(1);if(n==0){z.copy(prev);return;}cur.copy(x);
  for(unsigned j=1;j<n;++j){
    multiply(next,x,cur);term.copy(prev);mpfr_set_ui(k.v,j,MPFR_RNDN);scale(term,k.v);
    subtract(next,next,term);prev.copy(cur);cur.copy(next);
  }
  z.copy(cur);
}
inline void density(Interval& z,const Interval& x){
  const auto p=mpfr_get_prec(z.lo.v);Interval square(p),constant(p);Real two(p),tmp(p);
  multiply(square,x,x);negate(square,square);
  mpfr_div_2ui(square.lo.v,square.lo.v,1,MPFR_RNDD);
  mpfr_div_2ui(square.hi.v,square.hi.v,1,MPFR_RNDU);
  mpfr_exp(square.lo.v,square.lo.v,MPFR_RNDD);mpfr_exp(square.hi.v,square.hi.v,MPFR_RNDU);
  mpfr_const_pi(constant.lo.v,MPFR_RNDD);mpfr_const_pi(constant.hi.v,MPFR_RNDU);
  mpfr_mul_2ui(constant.lo.v,constant.lo.v,1,MPFR_RNDD);
  mpfr_mul_2ui(constant.hi.v,constant.hi.v,1,MPFR_RNDU);
  mpfr_rec_sqrt(tmp.v,constant.hi.v,MPFR_RNDD);
  mpfr_rec_sqrt(constant.hi.v,constant.lo.v,MPFR_RNDU);
  mpfr_set(constant.lo.v,tmp.v,MPFR_RNDN);multiply(z,square,constant);
}
inline void cdf_bounds(Interval& z,mpfr_srcptr x){
  const auto p=mpfr_get_prec(z.lo.v);Real two(p),rl(p),ru(p),arg(p),zl(p),zu(p);
  mpfr_set_ui(two.v,2,MPFR_RNDN);mpfr_rec_sqrt(rl.v,two.v,MPFR_RNDD);
  mpfr_rec_sqrt(ru.v,two.v,MPFR_RNDU);
#ifdef NORMAL_SURVIVAL
  mpfr_set(arg.v,x,MPFR_RNDN);
#else
  mpfr_neg(arg.v,x,MPFR_RNDN);
#endif
  mpfr_mul(zl.v,arg.v,mpfr_sgn(arg.v)>=0?rl.v:ru.v,MPFR_RNDD);
  mpfr_mul(zu.v,arg.v,mpfr_sgn(arg.v)>=0?ru.v:rl.v,MPFR_RNDU);
  mpfr_erfc(z.lo.v,zu.v,MPFR_RNDD);mpfr_erfc(z.hi.v,zl.v,MPFR_RNDU);
  mpfr_div_2ui(z.lo.v,z.lo.v,1,MPFR_RNDD);mpfr_div_2ui(z.hi.v,z.hi.v,1,MPFR_RNDU);
}
inline int evaluate(mpfr_ptr y,mpfr_rnd_t rnd){
  const auto p=mpfr_get_prec(y);Real input(p),a(p),b(p);mpfr_set(input.v,y,MPFR_RNDN);
  if(mpfr_zero_p(input.v))return mpfr_set_d(y,0.5,rnd);
  for(mpfr_prec_t w=std::max<mpfr_prec_t>(128,p+64);w<=65536;w*=2){
    Interval f(w);cdf_bounds(f,input.v);mpfr_set(a.v,f.lo.v,rnd);mpfr_set(b.v,f.hi.v,rnd);
    if(mpfr_equal_p(a.v,b.v))return mpfr_set(y,a.v,MPFR_RNDN);
  }
  fail("CDF point rounding unresolved; search is incomplete");return 0;
}
inline Real& coefficient_error(){static thread_local Real r(4096);return r;}
inline void taylor(mpfr_ptr scratch,mpz_srcptr tm,mpfr_srcptr nin,mpfr_t* out,
                   mpfr_srcptr nn,int degree,mpz_srcptr span){
  const auto p=mpfr_get_prec(scratch),w=std::max<mpfr_prec_t>(256,p+64);
  Real x(w),h(w),scale_factor(w),a(w),b(w),mid(w),r(w);
  Interval input(w),f(w),phi(w),poly(w),coefficient(w);
  mpfr_set_z(x.v,tm,MPFR_RNDN);mpfr_div(x.v,x.v,nin,MPFR_RNDN);input.point(x.v);
  mpfr_set_z(h.v,span,MPFR_RNDN);mpfr_div(h.v,h.v,nin,MPFR_RNDN);
  mpfr_set_ui(coefficient_error().v,0,MPFR_RNDN);cdf_bounds(f,x.v);density(phi,input);
  mpfr_set(scale_factor.v,nn,MPFR_RNDN);
  for(int i=0;i<=degree;++i){
    if(i==0){coefficient.copy(f);scale(coefficient,nn);}
    else {
      mpfr_mul(scale_factor.v,scale_factor.v,h.v,MPFR_RNDN);
      mpfr_div_ui(scale_factor.v,scale_factor.v,i,MPFR_RNDN);
      // Include the scale factor's rounding using directed recurrence below.
      hermite(poly,input,static_cast<unsigned>(i-1));
      if((i&1)==0)negate(poly,poly);
#ifdef NORMAL_SURVIVAL
      negate(poly,poly); // Q(x)=1-Phi(x), so every derivative changes sign.
#endif
      multiply(coefficient,phi,poly);
      Interval factor(w);factor.point(nn);
      for(int j=1;j<=i;++j){
        mpfr_mul(factor.lo.v,factor.lo.v,h.v,MPFR_RNDD);
        mpfr_mul(factor.hi.v,factor.hi.v,h.v,MPFR_RNDU);
        mpfr_div_ui(factor.lo.v,factor.lo.v,j,MPFR_RNDD);
        mpfr_div_ui(factor.hi.v,factor.hi.v,j,MPFR_RNDU);
      }
      multiply(coefficient,coefficient,factor);
    }
    mpfr_add(mid.v,coefficient.lo.v,coefficient.hi.v,MPFR_RNDN);
    mpfr_div_2ui(mid.v,mid.v,1,MPFR_RNDN);mpfr_set(out[i],mid.v,MPFR_RNDN);
    mpfr_sub(a.v,out[i],coefficient.lo.v,MPFR_RNDU);
    mpfr_sub(b.v,coefficient.hi.v,out[i],MPFR_RNDU);mpfr_max(r.v,a.v,b.v,MPFR_RNDU);
    mpfr_add(coefficient_error().v,coefficient_error().v,r.v,MPFR_RNDU);
  }
}
inline void derivative_bound(mpfr_ptr out,mpz_srcptr t0,mpz_srcptr t1,
                             mpfr_srcptr nin,int degree,mpz_srcptr span){
  const auto w=std::max<mpfr_prec_t>(256,mpfr_get_prec(out)+64);
  Interval input(w),h(w),phi(w);Real a(w),b(w),maximum(w);mpz_t end;mpz_init(end);
  // Include tm=t0+span even for a truncated final block.
  mpz_add(end,t0,span);if(mpz_cmp(end,t1)<0)mpz_set(end,t1);
  mpfr_set_z(input.lo.v,t0,MPFR_RNDD);mpfr_div(input.lo.v,input.lo.v,nin,MPFR_RNDD);
  mpfr_set_z(input.hi.v,end,MPFR_RNDU);mpfr_div(input.hi.v,input.hi.v,nin,MPFR_RNDU);
  hermite(h,input,static_cast<unsigned>(degree));density(phi,input);
  mpfr_abs(a.v,h.lo.v,MPFR_RNDU);mpfr_abs(b.v,h.hi.v,MPFR_RNDU);
  mpfr_max(maximum.v,a.v,b.v,MPFR_RNDU);mpfr_mul(out,maximum.v,phi.hi.v,MPFR_RNDU);
  mpz_clear(end);
}
inline void add_error(mpfr_ptr eps,mpfr_prec_t p){
  mpfr_add(eps,eps,coefficient_error().v,MPFR_RNDU);
  Real shift(128);mpfr_set_ui_2exp(shift.v,1,54-p,MPFR_RNDN);
  mpfr_add(eps,eps,shift.v,MPFR_RNDU);
}
inline void integer_coefficient(mpz_ptr out,mpfr_srcptr p,mpz_srcptr c){
  const auto e=mpfr_get_z_2exp(out,p);mpz_mul(out,out,c);
  if(e>=0)mpz_mul_2exp(out,out,static_cast<mp_bitcnt_t>(e));
  else {
    const auto k=static_cast<mp_bitcnt_t>(-e);mpz_t remainder,half;
    mpz_inits(remainder,half,(mpz_ptr)0);mpz_fdiv_r_2exp(remainder,out,k);
    mpz_fdiv_q_2exp(out,out,k);mpz_set_ui(half,1);mpz_mul_2exp(half,half,k-1);
    const int cmp=mpz_cmp(remainder,half);if(cmp>0||(cmp==0&&mpz_odd_p(out)))mpz_add_ui(out,out,1);
    mpz_clears(remainder,half,(mpz_ptr)0);
  }
}
}
#ifdef NORMAL_SURVIVAL
#define NAME "standard_normal_survival"
#else
#define NAME "standard_normal_cdf"
#endif
#define EVAL(y,rnd) normal_search::evaluate(y,rnd)
#define TAYLOR(tmp,tm,Nin,P,NN,d) normal_search::taylor(tmp,tm,Nin,P,NN,d,T)
#define BNDDIFF(tmp,t0,t1,N,d) normal_search::derivative_bound(tmp,t0,t1,N,d,T)
