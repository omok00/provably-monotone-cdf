// Research-only error-bound pilot; not a certifying search executable.
#define NORMAL_SURVIVAL
#include "normal.h"
#include <gmp.h>
#include <array>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
using normal_search::Real;
constexpr mpfr_prec_t precision=384;
struct Rational {
  mpq_t v;
  Rational(){mpq_init(v);}
  ~Rational(){mpq_clear(v);}
  Rational(const Rational&)=delete;
};
std::vector<long> chebyshev(int n){
  std::vector<long> a{1},b{0,1};
  if(n==0)return a;
  for(int i=2;i<=n;++i){
    std::vector<long> c(i+1,0);
    for(std::size_t j=0;j<b.size();++j)c[j+1]+=2*b[j];
    for(std::size_t j=0;j<a.size();++j)c[j]-=a[j];
    a=b;b=c;
  }
  return b;
}
void print_hex(mpfr_srcptr x){
  char* s=nullptr;mpfr_asprintf(&s,"%Ra",x);
  std::cout<<'"'<<s<<'"';mpfr_free_str(s);
}
void remainder(mpfr_ptr out,mpz_srcptr a,mpz_srcptr b,mpz_srcptr span,
               mpfr_srcptr nin,mpfr_srcptr nn,int degree){
  Real derivative(precision),h(precision);
  normal_search::derivative_bound(derivative.v,a,b,nin,degree,span);
  mpfr_set_z(h.v,span,MPFR_RNDU);mpfr_div(h.v,h.v,nin,MPFR_RNDU);
  mpfr_pow_ui(out,h.v,degree+1,MPFR_RNDU);
  for(int j=2;j<=degree+1;++j)mpfr_div_ui(out,out,j,MPFR_RNDU);
  mpfr_mul(out,out,derivative.v,MPFR_RNDU);mpfr_mul(out,out,nn,MPFR_RNDU);
}
void error_bound(mpfr_ptr out,double center,int e,unsigned long span,bool economize){
  const int degree=economize?11:9;
  Real x(precision),nin(precision),nn(precision),scratch(precision);
  mpz_t mid,a,b,t;mpz_inits(mid,a,b,t,(mpz_ptr)0);
  mpfr_set_d(x.v,center,MPFR_RNDN);mpfr_set_ui_2exp(nin.v,1,53-e,MPFR_RNDN);
  mpfr_mul(scratch.v,x.v,nin.v,MPFR_RNDN);
  if(!mpfr_integer_p(scratch.v))throw std::runtime_error("center is not on the input grid");
  mpfr_get_z(mid,scratch.v,MPFR_RNDN);mpz_set_ui(t,span);
  mpz_sub(a,mid,t);mpz_add(b,mid,t);
  normal_search::Interval value(precision);
  normal_search::cdf_bounds(value,x.v);
  const long exponent=mpfr_get_exp(value.lo.v);
  if(exponent!=mpfr_get_exp(value.hi.v)||exponent< -1021)
    throw std::runtime_error("pilot expects a normal output with a definite binade");
  mpfr_set_ui_2exp(nn.v,1,53-exponent,MPFR_RNDN);
  // Verify the same output binade at both full cell endpoints.
  for(auto endpoint:{a,b}){
    mpfr_set_z(x.v,endpoint,MPFR_RNDN);mpfr_div(x.v,x.v,nin.v,MPFR_RNDN);
    normal_search::cdf_bounds(value,x.v);
    if(mpfr_get_exp(value.lo.v)!=exponent||mpfr_get_exp(value.hi.v)!=exponent)
      throw std::runtime_error("cell crosses an output-binade boundary");
  }
  mpfr_t coefficients[12];
  for(auto& c:coefficients)mpfr_init2(c,precision);
  normal_search::taylor(scratch.v,mid,nin.v,coefficients,nn.v,degree,t);
  remainder(out,a,b,t,nin.v,nn.v,degree);
  // Same directed coefficient error and midpoint-shift allowance as the host.
  normal_search::add_error(out,precision);
  if(economize){
    std::array<Rational,12> original,changed;
    for(int j=0;j<=11;++j){
      mpfr_get_q(original[j].v,coefficients[j]);mpq_set(changed[j].v,original[j].v);
    }
    Rational term,scale,discarded,conversion,rounded,difference;
    for(int n:{10,11}){
      const auto cn=chebyshev(n);
      if(cn[n]!=(1L<<(n-1)))throw std::runtime_error("bad Chebyshev leading coefficient");
      mpq_set(scale.v,original[n].v);mpq_div_2exp(scale.v,scale.v,n-1);
      mpq_abs(term.v,scale.v);mpq_add(discarded.v,discarded.v,term.v);
      for(int j=0;j<=n;++j){
        mpq_set_si(term.v,cn[j],1);mpq_mul(term.v,term.v,scale.v);
        mpq_sub(changed[j].v,changed[j].v,term.v);
      }
    }
    if(mpq_sgn(changed[10].v)||mpq_sgn(changed[11].v))
      throw std::runtime_error("economized polynomial exceeds degree nine");
    // Verify the exact coefficient identity for every term, not only samples.
    for(int j=0;j<=11;++j){
      mpq_sub(difference.v,original[j].v,changed[j].v);mpq_set_ui(rounded.v,0,1);
      for(int n:{10,11})if(j<=n){
        mpq_set(scale.v,original[n].v);mpq_div_2exp(scale.v,scale.v,n-1);
        mpq_set_si(term.v,chebyshev(n)[j],1);mpq_mul(term.v,term.v,scale.v);
        mpq_add(rounded.v,rounded.v,term.v);
      }
      if(mpq_cmp(difference.v,rounded.v))throw std::runtime_error("economization identity failed");
    }
    for(int j=0;j<=9;++j){
      mpfr_set_q(scratch.v,changed[j].v,MPFR_RNDN);mpfr_get_q(rounded.v,scratch.v);
      mpq_sub(difference.v,changed[j].v,rounded.v);mpq_abs(difference.v,difference.v);
      mpq_add(conversion.v,conversion.v,difference.v);
    }
    mpq_add(discarded.v,discarded.v,conversion.v);
    mpfr_set_q(scratch.v,discarded.v,MPFR_RNDU);mpfr_add(out,out,scratch.v,MPFR_RNDU);
  }
  for(auto& c:coefficients)mpfr_clear(c);
  mpz_clears(mid,a,b,t,(mpz_ptr)0);
}
int main(){
  std::cout<<std::setprecision(17);
  std::cout<<"{\"kind\":\"rigorous_error_bound_pilot_not_search_coverage\",\"working_precision\":384,\"rows\":[";
  bool first=true;
  for(double x:{22.,28.,31.5,32.5,33.5}){
    const int e=x<32?5:6;const unsigned long span=1UL<<25;
    Real old(precision),same(precision),larger(precision),ratio(precision);
    error_bound(old.v,x,e,span,false);error_bound(same.v,x,e,span,true);
    error_bound(larger.v,x,e,span*7/4,true);
    if(mpfr_cmp(larger.v,old.v)>=0)throw std::runtime_error("larger cell error bound did not fit");
    if(!first)std::cout<<",";first=false;
    std::cout<<"{\"absolute_x\":"<<x<<",\"input_exponent\":"<<e<<",\"old_radius_inputs\":"<<span
      <<",\"new_radius_inputs\":"<<span*7/4<<",\"error_bound_reduction_same_cell\":";
    mpfr_div(ratio.v,old.v,same.v,MPFR_RNDD);std::cout<<mpfr_get_d(ratio.v,MPFR_RNDD);
    mpfr_div(ratio.v,larger.v,old.v,MPFR_RNDU);
    std::cout<<",\"larger_cell_bound_over_old_bound\":"<<mpfr_get_d(ratio.v,MPFR_RNDU)
      <<",\"old_error_upper_hex\":";print_hex(old.v);
    std::cout<<",\"economized_error_upper_hex\":";print_hex(same.v);
    std::cout<<",\"enlarged_error_upper_hex\":";print_hex(larger.v);
    std::cout<<",\"original_degree\":9,\"final_degree\":9,\"exact_coefficient_identity_checked\":true}";
  }
  std::cout<<"],\"adds_global_search_coverage\":false,\"slz_integration_tested\":false,\"global_totality_proved\":false}\n";
}
