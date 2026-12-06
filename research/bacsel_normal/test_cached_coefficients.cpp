#include <normal.h>
#include <cmath>
#include <iostream>
#include <stdexcept>
using normal_search::Real;
int main(){
  unsigned cells=0,coefficients_checked=0;
  for(double center:{0.5,0x1.910f7e7f3b0c7p-51,22.,28.,31.5,32.5,33.5,37.5193793471445,38.25}){
    int e;std::frexp(center,&e);
    for(unsigned long span:{1UL<<10,1UL<<25,(1UL<<25)*7/4}){
      for(int degree:{1,2,3,9,11,15}){
        Real nin(384),nn(384),scratch(384),old_error(4096);
        mpz_t mid,t;mpz_inits(mid,t,(mpz_ptr)0);mpz_set_ui(t,span);
        mpfr_set_ui_2exp(nin.v,1,53-e,MPFR_RNDN);mpfr_set_d(scratch.v,center,MPFR_RNDN);
        mpfr_mul(scratch.v,scratch.v,nin.v,MPFR_RNDN);mpfr_get_z(mid,scratch.v,MPFR_RNDN);
        normal_search::Interval f(512);mpfr_set_d(scratch.v,center,MPFR_RNDN);normal_search::cdf_bounds(f,scratch.v);
        const long exponent=std::max<long>(mpfr_get_exp(f.lo.v),-1021);
        mpfr_set_ui_2exp(nn.v,1,53-exponent,MPFR_RNDN);
        mpfr_t old[16],cached[16];for(int i=0;i<16;++i){mpfr_init2(old[i],384);mpfr_init2(cached[i],384);}
        normal_search::taylor_uncached(scratch.v,mid,nin.v,old,nn.v,degree,t);
        mpfr_set(old_error.v,normal_search::coefficient_error().v,MPFR_RNDN);
        normal_search::taylor_original(scratch.v,mid,nin.v,cached,nn.v,degree,t);
        for(int i=0;i<=degree;++i){
          if(!mpfr_equal_p(old[i],cached[i])||mpfr_signbit(old[i])!=mpfr_signbit(cached[i]))
            throw std::runtime_error("cached coefficient differs from original recurrence");
          ++coefficients_checked;
        }
        if(!mpfr_equal_p(old_error.v,normal_search::coefficient_error().v)
           ||mpfr_signbit(old_error.v)!=mpfr_signbit(normal_search::coefficient_error().v))
          throw std::runtime_error("cached coefficient error budget differs");
        for(int i=0;i<16;++i){mpfr_clear(old[i]);mpfr_clear(cached[i]);}
        mpz_clears(mid,t,(mpz_ptr)0);++cells;
      }
    }
  }
  std::cout<<"{\"cases\":"<<cells<<",\"coefficient_checks\":"<<coefficients_checked
    <<",\"coefficient_values_and_zero_signs_identical\":true,\"error_budgets_identical\":true}\n";
}
