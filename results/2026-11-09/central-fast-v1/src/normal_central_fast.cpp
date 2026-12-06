#include "normal_central_fast.hpp"
#include "normal_central_constants.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace monotone_cdf {
namespace {
constexpr double inf = std::numeric_limits<double>::infinity();
struct Interval { double lo, hi; };
double down(double x) { return std::nextafter(x, -inf); }
double up(double x) { return std::nextafter(x, inf); }
Interval point(double x) { return {x, x}; }
Interval add(Interval a, Interval b) { return {down(a.lo+b.lo), up(a.hi+b.hi)}; }
Interval widen(Interval a, double radius) { return {down(a.lo-radius), up(a.hi+radius)}; }
Interval mul(Interval a, Interval b) {
  const double p[] = {a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi};
  return {down(*std::min_element(p,p+4)), up(*std::max_element(p,p+4))};
}
struct Sum { double hi, lo; };
Sum two_sum(double a, double b) {
  const double s=a+b, bv=s-a, av=s-bv;
  return {s,(a-av)+(b-bv)};
}
Sum two_product(double a, double b) {
  const double h=a*b;
  return {h,std::fma(a,b,-h)};
}
}

bool normal_central_fast(double x, double& answer) {
  using namespace central_constants;
  if (!std::isfinite(x) || std::abs(x)>1) return false;
  if (std::abs(x)<=0x1p-55) { answer=0.5; return true; }
  // r.hi+r.lo = x^2/2 exactly on the stated domain.
  const Sum r=two_product(0.5*x,x);
  double p=coefficients[24].hi;
  Interval error_coeff[24];
  for (int k=23;k>=0;--k) {
    const Sum product=two_product(p,r.hi);
    const Sum sum=two_sum(product.hi,coefficients[k].hi);
    p=sum.hi;
    error_coeff[k]=add(add(point(product.lo),point(sum.lo)),
                       widen(point(coefficients[k].lo),coefficients[k].radius));
  }
  // Compensated Horner: the small correction is enclosed separately from p.
  Interval correction=widen(point(coefficients[24].lo),coefficients[24].radius);
  for (int k=23;k>=0;--k)
    correction=add(mul(correction,point(r.hi)),error_coeff[k]);
  // |d-P'(r.hi)|<2^-40. Taylor's quadratic remainder is <=r.lo^2.
  double d=24*coefficients[24].hi;
  for (int k=22;k>=0;--k) d=std::fma(d,r.hi,(k+1)*coefficients[k+1].hi);
  const double change=d*r.lo;
  const double argument_error=up(up(0x1p-39*std::abs(r.lo))+up(r.lo*r.lo));
  correction=add(correction,point(change));
  correction=widen(correction,up(argument_error+0x1p-114));
  // Exact C=1/sqrt(2*pi) is enclosed by density.hi+lo +/- radius.
  const Sum a=two_product(x,density.hi);
  Interval a_error=add(point(a.lo),mul(point(x),point(density.lo)));
  a_error=widen(a_error,up(std::abs(x)*density.radius));
  const Sum b=two_product(a.hi,p);
  const Sum result=two_sum(0.5,b.hi);
  Interval residual=add(point(result.lo),point(b.lo));
  residual=add(residual,mul(point(a.hi),correction));
  residual=add(residual,mul(point(p),a_error));
  residual=add(residual,mul(a_error,correction));
  // These are rounded endpoints of h+[residual.lo,residual.hi], not
  // outward-rounded binary64 endpoints of the complete CDF interval.
  const double lower=result.hi+residual.lo, upper=result.hi+residual.hi;
  if (lower!=upper || !std::isfinite(lower)) return false;
  answer=lower;
  return true;
}
}
