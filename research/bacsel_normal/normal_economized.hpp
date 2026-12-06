// GPL-2.0-or-later. Included after the original normal-search definitions.
// The SLZ polynomial still has degree 9. Its analytic remainder uses degree 11.
#pragma once
#include <array>
#include <gmp.h>

namespace normal_search {
inline unsigned long approximation_degree(unsigned long degree){return degree==9?11:degree;}
inline constexpr long chebyshev10[12]={-1,0,50,0,-400,0,1120,0,-1280,0,512,0};
inline constexpr long chebyshev11[12]={0,-11,0,220,0,-1232,0,2816,0,-2816,0,1024};
struct EconomizedRational {
  mpq_t v;
  EconomizedRational(){mpq_init(v);}
  ~EconomizedRational(){mpq_clear(v);}
  EconomizedRational(const EconomizedRational&)=delete;
};
inline void taylor(mpfr_ptr scratch,mpz_srcptr tm,mpfr_srcptr nin,mpfr_t* out,
                   mpfr_srcptr nn,int degree,mpz_srcptr span){
  if(degree!=9){taylor_original(scratch,tm,nin,out,nn,degree,span);return;}
  const auto p=mpfr_get_prec(scratch);
  mpfr_t high[12];for(auto& value:high)mpfr_init2(value,p);
  taylor_original(scratch,tm,nin,high,nn,11,span);
  std::array<EconomizedRational,12> original,changed;
  for(int j=0;j<=11;++j){mpfr_get_q(original[j].v,high[j]);mpq_set(changed[j].v,original[j].v);}
  EconomizedRational term,scale,extra,rounded,difference;
  for(int n:{10,11}){
    const long* cn=n==10?chebyshev10:chebyshev11;
    mpq_set(scale.v,original[n].v);mpq_div_2exp(scale.v,scale.v,n-1);
    mpq_abs(term.v,scale.v);mpq_add(extra.v,extra.v,term.v);
    for(int j=0;j<=n;++j){
      mpq_set_si(term.v,cn[j],1);mpq_mul(term.v,term.v,scale.v);
      mpq_sub(changed[j].v,changed[j].v,term.v);
    }
  }
  if(mpq_sgn(changed[10].v)||mpq_sgn(changed[11].v))fail("economization degree cancellation failed");
  for(int j=0;j<=9;++j){
    mpfr_set_q(out[j],changed[j].v,MPFR_RNDN);mpfr_get_q(rounded.v,out[j]);
    mpq_sub(difference.v,changed[j].v,rounded.v);mpq_abs(difference.v,difference.v);
    mpq_add(extra.v,extra.v,difference.v);
  }
  // Include both discarded Chebyshev terms and the exact coefficient conversion
  // error in the same uniform-error budget consumed by the existing SLZ gate.
  Real bound(4096);mpfr_set_q(bound.v,extra.v,MPFR_RNDU);
  mpfr_add(coefficient_error().v,coefficient_error().v,bound.v,MPFR_RNDU);
  for(auto& value:high)mpfr_clear(value);
}
}
