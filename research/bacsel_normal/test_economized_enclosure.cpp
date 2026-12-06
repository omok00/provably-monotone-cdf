// Independent point regressions for the actual compiled host remainder budget.
#define NORMAL_SURVIVAL
#include <normal.h>
#include "taylor.h"
#include <cmath>
#include <iostream>
#include <stdexcept>
using normal_search::Real;
struct Rational {
  mpq_t v;
  Rational(){mpq_init(v);}~Rational(){mpq_clear(v);}
};
void oracle(mpfr_ptr lo,mpfr_ptr hi,mpz_srcptr position,mpfr_srcptr nin){
  Real x(1024),two(1024),sl(1024),su(1024),al(1024),au(1024);
  mpfr_set_z(x.v,position,MPFR_RNDN);mpfr_div(x.v,x.v,nin,MPFR_RNDN);
  mpfr_set_ui(two.v,2,MPFR_RNDN);
  mpfr_sqrt(sl.v,two.v,MPFR_RNDD);mpfr_sqrt(su.v,two.v,MPFR_RNDU);
  mpfr_div(al.v,x.v,su.v,MPFR_RNDD);mpfr_div(au.v,x.v,sl.v,MPFR_RNDU);
  mpfr_erfc(lo,au.v,MPFR_RNDD);mpfr_erfc(hi,al.v,MPFR_RNDU);
  mpfr_div_2ui(lo,lo,1,MPFR_RNDD);mpfr_div_2ui(hi,hi,1,MPFR_RNDU);
}
#ifndef EXPECT_REMAINDER_ORDER
#define EXPECT_REMAINDER_ORDER 11
#endif
int main(){
  if(normal_search::approximation_degree(9)!=EXPECT_REMAINDER_ORDER)throw std::runtime_error("wrong adapter header");
  int cells=0,checks=0;Real largest(1024);mpfr_set_zero(largest.v,0);
  for(double center:{0.5,0x1.910f7e7f3b0c7p-51,22.,28.,31.5,32.5,33.5,37.5193793471445,38.25}){
    int e;std::frexp(center,&e);
    for(int shape=0;shape<3;++shape){
      mpz_t mid,a,b,t,position,delta;mpz_inits(mid,a,b,t,position,delta,(mpz_ptr)0);
      const unsigned long span=shape==0?(1UL<<25):(1UL<<25)*7/4;
      Real nin(384),nn(384),scratch(384),tau(384),eps(384),lo(1024),hi(1024);
      mpfr_set_ui_2exp(nin.v,1,53-e,MPFR_RNDN);mpfr_set_d(scratch.v,center,MPFR_RNDN);
      mpfr_mul(scratch.v,scratch.v,nin.v,MPFR_RNDN);mpfr_get_z(mid,scratch.v,MPFR_RNDN);
      mpz_set_ui(t,span);mpz_sub(a,mid,t);
      if(shape==2)mpz_add_ui(b,a,span/2);else mpz_add(b,mid,t);
      oracle(lo.v,hi.v,a,nin.v);
      const long output_exp=std::max<long>(mpfr_get_exp(lo.v),-1021);
      if(output_exp!=std::max<long>(mpfr_get_exp(hi.v),-1021))throw std::runtime_error("uncertain binade");
      mpz_sub_ui(position,b,1);oracle(lo.v,hi.v,position,nin.v);
      if(output_exp!=std::max<long>(mpfr_get_exp(lo.v),-1021)||output_exp!=std::max<long>(mpfr_get_exp(hi.v),-1021))
        throw std::runtime_error("test cell crosses binades");
      mpfr_set_ui_2exp(nn.v,1,53-output_exp,MPFR_RNDN);
      mpfr_set_ui(tau.v,1,MPFR_RNDN);
      // Call the compiled BaCSeL remainder routine, not the standalone pilot.
      bnddiff(eps.v,tau.v,scratch.v,nin.v,t,a,b,9);mpfr_mul(eps.v,eps.v,nn.v,MPFR_RNDU);
      mpfr_t coefficients[10];for(auto& c:coefficients)mpfr_init2(c,384);
      normal_search::taylor(scratch.v,mid,nin.v,coefficients,nn.v,9,t);
      normal_search::add_error(eps.v,384);
      if(mpfr_sgn(eps.v)<=0)throw std::runtime_error("invalid host error bound");
      for(unsigned long k=0;k<=16;++k){
        mpz_sub(delta,b,a);mpz_sub_ui(delta,delta,1);mpz_mul_ui(delta,delta,k);mpz_fdiv_q_ui(delta,delta,16);
        mpz_add(position,a,delta);
        Rational v,den,p,c;mpz_sub(delta,position,mid);mpq_set_z(v.v,delta);mpq_set_z(den.v,t);mpq_div(v.v,v.v,den.v);
        mpfr_get_q(p.v,coefficients[9]);
        for(int j=8;j>=0;--j){mpq_mul(p.v,p.v,v.v);mpfr_get_q(c.v,coefficients[j]);mpq_add(p.v,p.v,c.v);}
        oracle(lo.v,hi.v,position,nin.v);mpfr_mul(lo.v,lo.v,nn.v,MPFR_RNDD);mpfr_mul(hi.v,hi.v,nn.v,MPFR_RNDU);
        Real pl(1024),pu(1024),left(1024),right(1024),bound(1024),ratio(1024);
        mpfr_set_q(pl.v,p.v,MPFR_RNDD);mpfr_set_q(pu.v,p.v,MPFR_RNDU);
        mpfr_sub(left.v,lo.v,pu.v,MPFR_RNDD);mpfr_sub(right.v,hi.v,pl.v,MPFR_RNDU);
        mpfr_abs(left.v,left.v,MPFR_RNDU);mpfr_abs(right.v,right.v,MPFR_RNDU);mpfr_max(bound.v,left.v,right.v,MPFR_RNDU);
        if(mpfr_cmp(bound.v,eps.v)>0)throw std::runtime_error("actual host budget misses independent residual enclosure");
        mpfr_div(ratio.v,bound.v,eps.v,MPFR_RNDU);mpfr_max(largest.v,largest.v,ratio.v,MPFR_RNDU);++checks;
      }
      for(auto& c:coefficients)mpfr_clear(c);mpz_clears(mid,a,b,t,position,delta,(mpz_ptr)0);++cells;
    }
  }
  std::cout<<"{\"cells\":"<<cells<<",\"point_checks\":"<<checks
    <<",\"max_residual_upper_over_host_bound\":"<<mpfr_get_d(largest.v,MPFR_RNDU)
    <<",\"independent_oracle_precision\":1024,\"full_and_truncated_cells\":true}\n";
}
