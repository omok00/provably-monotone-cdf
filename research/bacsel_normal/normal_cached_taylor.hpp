// GPL-2.0-or-later. Cache recurrence prefixes without changing their operations.
#pragma once
namespace normal_search {
inline void taylor_original(mpfr_ptr scratch,mpz_srcptr tm,mpfr_srcptr nin,mpfr_t* out,
                            mpfr_srcptr nn,int degree,mpz_srcptr span){
  const auto p=mpfr_get_prec(scratch),w=std::max<mpfr_prec_t>(256,p+64);
  Real x(w),h(w),a(w),b(w),mid(w),r(w),k(w);
  Interval input(w),f(w),phi(w),poly(w),coefficient(w),factor(w);
  Interval previous(w),current(w),next(w),term(w);
  mpfr_set_z(x.v,tm,MPFR_RNDN);mpfr_div(x.v,x.v,nin,MPFR_RNDN);input.point(x.v);
  mpfr_set_z(h.v,span,MPFR_RNDN);mpfr_div(h.v,h.v,nin,MPFR_RNDN);
  mpfr_set_ui(coefficient_error().v,0,MPFR_RNDN);cdf_bounds(f,x.v);density(phi,input);
  factor.point(nn);previous.integer(1);current.copy(input);
  for(int i=0;i<=degree;++i){
    if(i==0){coefficient.copy(f);scale(coefficient,nn);}
    else {
      // These are the same directed operations as the old j=1..i prefix.
      mpfr_mul(factor.lo.v,factor.lo.v,h.v,MPFR_RNDD);
      mpfr_mul(factor.hi.v,factor.hi.v,h.v,MPFR_RNDU);
      mpfr_div_ui(factor.lo.v,factor.lo.v,i,MPFR_RNDD);
      mpfr_div_ui(factor.hi.v,factor.hi.v,i,MPFR_RNDU);
      if(i==1)poly.copy(previous);
      else if(i==2)poly.copy(current);
      else {
        multiply(next,input,current);term.copy(previous);
        mpfr_set_ui(k.v,i-2,MPFR_RNDN);scale(term,k.v);
        subtract(next,next,term);previous.copy(current);current.copy(next);
        poly.copy(current);
      }
      if((i&1)==0)negate(poly,poly);
#ifdef NORMAL_SURVIVAL
      negate(poly,poly);
#endif
      multiply(coefficient,phi,poly);multiply(coefficient,coefficient,factor);
    }
    mpfr_add(mid.v,coefficient.lo.v,coefficient.hi.v,MPFR_RNDN);
    mpfr_div_2ui(mid.v,mid.v,1,MPFR_RNDN);mpfr_set(out[i],mid.v,MPFR_RNDN);
    mpfr_sub(a.v,out[i],coefficient.lo.v,MPFR_RNDU);
    mpfr_sub(b.v,coefficient.hi.v,out[i],MPFR_RNDU);mpfr_max(r.v,a.v,b.v,MPFR_RNDU);
    mpfr_add(coefficient_error().v,coefficient_error().v,r.v,MPFR_RNDU);
  }
}
#ifndef NORMAL_ECONOMIZATION_ENABLED
inline unsigned long approximation_degree(unsigned long degree){return degree;}
inline void taylor(mpfr_ptr scratch,mpz_srcptr tm,mpfr_srcptr nin,mpfr_t* out,
                   mpfr_srcptr nn,int degree,mpz_srcptr span){
  taylor_original(scratch,tm,nin,out,nn,degree,span);
}
#endif
}
