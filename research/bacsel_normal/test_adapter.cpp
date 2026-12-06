// Independent formula and Taylor-enclosure checks for the research adapter.
#include "normal.h"
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace normal_search;
void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
void reference(Interval& f,mpfr_srcptr x){
  const auto p=mpfr_get_prec(f.lo.v);Real two(p),l(p),u(p),a(p),zl(p),zu(p);
  mpfr_set_ui(two.v,2,MPFR_RNDN);mpfr_sqrt(l.v,two.v,MPFR_RNDD);mpfr_sqrt(u.v,two.v,MPFR_RNDU);
#ifdef NORMAL_SURVIVAL
  mpfr_neg(a.v,x,MPFR_RNDN);
#else
  mpfr_set(a.v,x,MPFR_RNDN);
#endif
  mpfr_div(zl.v,a.v,mpfr_sgn(a.v)>=0?u.v:l.v,MPFR_RNDD);
  mpfr_div(zu.v,a.v,mpfr_sgn(a.v)>=0?l.v:u.v,MPFR_RNDU);
  mpfr_erf(f.lo.v,zl.v,MPFR_RNDD);mpfr_erf(f.hi.v,zu.v,MPFR_RNDU);
  mpfr_add_ui(f.lo.v,f.lo.v,1,MPFR_RNDD);mpfr_add_ui(f.hi.v,f.hi.v,1,MPFR_RNDU);
  mpfr_div_2ui(f.lo.v,f.lo.v,1,MPFR_RNDD);mpfr_div_2ui(f.hi.v,f.hi.v,1,MPFR_RNDU);
}
int main(){try{
  unsigned points=0,polynomials=0;
  for(double center:{-40.,-37.5,-8.,-2.,-1.,-0.5,-0x1p-50,0.,0x1p-50,0.5,1.,2.,8.,37.5,40.}){
    Real x(2048);mpfr_set_d(x.v,center,MPFR_RNDN);Interval narrow(128),ref(2048);
    cdf_bounds(narrow,x.v);reference(ref,x.v);
    require(mpfr_cmp(narrow.lo.v,ref.lo.v)<=0&&mpfr_cmp(ref.hi.v,narrow.hi.v)<=0,
            "CDF interval fails independent centered-erf inclusion");++points;
    for(int d=1;d<=5;++d){
      mpz_t tm,span,first,last;mpz_inits(tm,span,first,last,(mpz_ptr)0);
      Real nin(2048),nn(2048),scaled(2048),scratch(128),derivative(2048),eps(2048),tmp(2048),h(2048);
      mpfr_set_ui_2exp(nin.v,1,128,MPFR_RNDN);mpfr_set_ui_2exp(nn.v,1,53,MPFR_RNDN);
      mpfr_mul(scaled.v,x.v,nin.v,MPFR_RNDN);mpfr_get_z(tm,scaled.v,MPFR_RNDN);
      mpz_set_ui(span,1);mpz_mul_2exp(span,span,112);mpz_sub(first,tm,span);mpz_add(last,tm,span);
      mpfr_t coefficients[6];for(int i=0;i<=d;++i)mpfr_init2(coefficients[i],128);
      taylor(scratch.v,tm,nin.v,coefficients,nn.v,d,span);
      derivative_bound(derivative.v,first,last,nin.v,d,span);
      mpfr_set_ui_2exp(h.v,1,-16,MPFR_RNDN);mpfr_pow_ui(eps.v,h.v,d+1,MPFR_RNDU);
      mpfr_mul(eps.v,eps.v,derivative.v,MPFR_RNDU);
      for(int i=2;i<=d+1;++i)mpfr_div_ui(eps.v,eps.v,i,MPFR_RNDU);
      mpfr_mul(eps.v,eps.v,nn.v,MPFR_RNDU);mpfr_add(eps.v,eps.v,coefficient_error().v,MPFR_RNDU);
      for(int j=-4;j<=4;++j){
        Interval p(2048),term(2048),v(2048),actual(2048);Real at(2048);
        mpfr_set_si(v.lo.v,j,MPFR_RNDN);mpfr_div_2ui(v.lo.v,v.lo.v,2,MPFR_RNDN);mpfr_set(v.hi.v,v.lo.v,MPFR_RNDN);
        p.point(coefficients[d]);
        for(int i=d-1;i>=0;--i){multiply(p,p,v);mpfr_add(p.lo.v,p.lo.v,coefficients[i],MPFR_RNDD);
          mpfr_add(p.hi.v,p.hi.v,coefficients[i],MPFR_RNDU);}
        mpfr_mul(at.v,v.lo.v,h.v,MPFR_RNDN);mpfr_add(at.v,at.v,x.v,MPFR_RNDN);
        reference(actual,at.v);scale(actual,nn.v);
        mpfr_sub(p.lo.v,p.lo.v,eps.v,MPFR_RNDD);mpfr_add(p.hi.v,p.hi.v,eps.v,MPFR_RNDU);
        require(mpfr_cmp(p.lo.v,actual.lo.v)<=0&&mpfr_cmp(actual.hi.v,p.hi.v)<=0,
                "Taylor/remainder interval fails independent reference inclusion");++polynomials;
      }
      for(int i=0;i<=d;++i)mpfr_clear(coefficients[i]);mpz_clears(tm,span,first,last,(mpz_ptr)0);
    }
  }
  std::cout<<points<<" independent point intervals, "<<polynomials<<" Taylor/remainder inclusions passed\n";
  return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
