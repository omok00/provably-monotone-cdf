// Numerical regression for the analytic uniform interval-width theorem.
// GPL-2.0-or-later, like the search adapter. This is not a totality proof.
#include "normal.h"
#include <cmath>
#include <cstdint>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>
using namespace normal_search;
static void require(bool ok,const char* s){if(!ok)throw std::runtime_error(s);}
static void independent_reference(Interval& ref,mpfr_srcptr x){
  const auto p=mpfr_get_prec(ref.lo.v);
  Real a(p),b(p),two(p),lower(p),upper(p);
  mpfr_set_ui(two.v,2,MPFR_RNDN);
  mpfr_sqrt(a.v,two.v,MPFR_RNDD);mpfr_sqrt(b.v,two.v,MPFR_RNDU);
  mpfr_div(lower.v,x,mpfr_sgn(x)>=0?b.v:a.v,MPFR_RNDD);
  mpfr_div(upper.v,x,mpfr_sgn(x)>=0?a.v:b.v,MPFR_RNDU);
  mpfr_erf(ref.lo.v,lower.v,MPFR_RNDD);mpfr_erf(ref.hi.v,upper.v,MPFR_RNDU);
  mpfr_add_ui(ref.lo.v,ref.lo.v,1,MPFR_RNDD);mpfr_add_ui(ref.hi.v,ref.hi.v,1,MPFR_RNDU);
  mpfr_div_2ui(ref.lo.v,ref.lo.v,1,MPFR_RNDD);mpfr_div_2ui(ref.hi.v,ref.hi.v,1,MPFR_RNDU);
}
int main(){try{
  std::vector<double> inputs;
  for(int e=-55;e<=6;++e)for(double m:{1.,1.25,1.5,1.75})for(int sign:{-1,1}){
    const double x=sign*std::ldexp(m,e);if(-40<x&&x<9&&std::abs(x)>0x1p-55)inputs.push_back(x);
  }
  for(double x:{-40.,-38.5,-37.5193793471445,-8.,-1.,0x1.910f7e7f3b0c7p-51,8.,9.})
    for(double y:{std::nextafter(x,-INFINITY),x,std::nextafter(x,INFINITY)})
      if(-40<y&&y<9&&std::abs(y)>0x1p-55)inputs.push_back(y);
  std::mt19937_64 rng(0x512864);
  for(int i=0;i<512;++i){const double u=std::ldexp(static_cast<double>(rng()>>11),-53);inputs.push_back(-40+49*u);}
  unsigned count=0;double max_scaled=0;
  for(double x:inputs){
    Real input(2048);mpfr_set_d(input.v,x,MPFR_RNDN);Interval ref(2048);independent_reference(ref,input.v);
    require(mpfr_sgn(ref.lo.v)>0,"independent reference must resolve positive CDF");
    const auto exponent=std::min(mpfr_get_exp(ref.lo.v),mpfr_get_exp(ref.hi.v));
    const auto spacing_exp=std::max<mpfr_exp_t>(-1074,exponent-53);
    for(mpfr_prec_t p:{128,192,256}){
      Interval bounds(p);cdf_bounds(bounds,input.v);Real width(2048),limit(2048),ratio(2048);
      require(mpfr_cmp(bounds.lo.v,ref.lo.v)<=0&&mpfr_cmp(ref.hi.v,bounds.hi.v)<=0,"reference not enclosed");
      mpfr_sub(width.v,bounds.hi.v,bounds.lo.v,MPFR_RNDU);
      mpfr_set_ui_2exp(limit.v,1,spacing_exp+68-p,MPFR_RNDN);
      require(mpfr_cmp(width.v,limit.v)<0,"analytic uniform width bound violated");
      mpfr_div(ratio.v,width.v,limit.v,MPFR_RNDU);max_scaled=std::max(max_scaled,mpfr_get_d(ratio.v,MPFR_RNDU));
      if(p==256)require(mpfr_get_d(bounds.lo.v,MPFR_RNDN)==mpfr_get_d(bounds.hi.v,MPFR_RNDN),"256-bit witness undecided");
      ++count;
    }
  }
  std::cout<<"inputs="<<inputs.size()<<" width_checks="<<count<<" max_width_over_proved_bound="<<max_scaled<<"\n";
  return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}}
