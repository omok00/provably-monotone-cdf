#include "normal_central_fast.hpp"
#include "normal_checked.hpp"
#include <mpfr.h>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

namespace {
std::uint64_t bits(double x) { std::uint64_t u; std::memcpy(&u,&x,8); return u; }
struct Oracle {
  mpfr_t input,cl,cu,zl,zu,lo,hi,two;
  Oracle() {
    mpfr_inits2(256,input,cl,cu,zl,zu,lo,hi,two,(mpfr_ptr)0);
    mpfr_set_ui(two,2,MPFR_RNDN);
    mpfr_rec_sqrt(cl,two,MPFR_RNDD); mpfr_rec_sqrt(cu,two,MPFR_RNDU);
  }
  ~Oracle() { mpfr_clears(input,cl,cu,zl,zu,lo,hi,two,(mpfr_ptr)0); }
  double operator()(double x) {
    mpfr_set_d(input,x,MPFR_RNDN);
    mpfr_mul(zl,input,x>=0?cl:cu,MPFR_RNDD);
    mpfr_mul(zu,input,x>=0?cu:cl,MPFR_RNDU);
    // Independent central-erf formula, not the runtime erfc formula.
    mpfr_erf(lo,zl,MPFR_RNDD); mpfr_erf(hi,zu,MPFR_RNDU);
    mpfr_add_ui(lo,lo,1,MPFR_RNDD); mpfr_add_ui(hi,hi,1,MPFR_RNDU);
    mpfr_div_2ui(lo,lo,1,MPFR_RNDD); mpfr_div_2ui(hi,hi,1,MPFR_RNDU);
    const double a=mpfr_get_d(lo,MPFR_RNDN),b=mpfr_get_d(hi,MPFR_RNDN);
    if(bits(a)!=bits(b)) throw std::runtime_error("independent oracle unresolved");
    return a;
  }
};
volatile double sink=0;
template<class F> double ns(F f,const std::vector<double>& v) {
  double sum=0;
  const auto start=std::chrono::steady_clock::now();
  for(int k=0;k<3;++k) for(double x:v) sum+=f(x);
  const auto stop=std::chrono::steady_clock::now();sink=sum;
  return std::chrono::duration<double,std::nano>(stop-start).count()/(3*v.size());
}
}

int main(int argc,char** argv) {
  try {
    if(argc!=2) throw std::runtime_error("usage: normal-central-fast-tool report.json");
    static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits==53);
    if(std::fegetround()!=FE_TONEAREST) throw std::runtime_error("requires nearest/even");
    volatile double minimum=0x1p-1022;
    if(minimum*0.5!=0x1p-1023) throw std::runtime_error("requires gradual underflow");
    std::mt19937_64 random(20261109);
    std::vector<double> samples{0.,-0.,1.,-1.,0x1p-55,-0x1p-55,
      0x1.910f7e7f3b0c7p-51,-0x1.910f7e7f3b0c7p-51};
    for(double x:std::vector<double>(samples)) {
      samples.push_back(std::nextafter(x,-INFINITY));
      samples.push_back(std::nextafter(x,INFINITY));
    }
    std::uniform_real_distribution<double> uniform(-1,1);
    for(int k=0;k<20000;++k) samples.push_back(uniform(random));
    for(int k=0;k<20000;++k) {
      const unsigned e=1+random()%55;
      double x=std::ldexp(1.+double(random()>>11)*0x1p-53,-int(e));
      samples.push_back((random()&1)?x:-x);
    }
    for(int k=-10000;k<=10000;++k) samples.push_back(double(k)/10000);
    Oracle oracle;
    std::uint64_t accepted=0,rejected=0,adjacent=0,inside_declined=0;
    std::vector<double> declined;
    for(double x:samples) {
      double y=123;
      const bool ok=monotone_cdf::normal_central_fast(x,y);
      if(!ok) {
        ++rejected;if(std::abs(x)<=1)++inside_declined;declined.push_back(x);
        if(bits(monotone_cdf::normal_central_hybrid_checked(x))!=bits(oracle(x)))
          throw std::runtime_error("declined input fallback disagrees with oracle");
        continue;
      }
      ++accepted;
      const double expected=oracle(x);
      if(bits(y)!=bits(expected)) {
        std::cerr<<"wrong at "<<std::hexfloat<<x<<" got "<<y<<" expected "<<expected<<'\n';
        throw std::runtime_error("fast certificate disagrees with directed oracle");
      }
      const double next=std::nextafter(x,INFINITY);double yn;
      if(monotone_cdf::normal_central_fast(next,yn)) {
        ++adjacent;
        if(y>yn)throw std::runtime_error("adjacent input reversal");
        if(bits(yn)!=bits(oracle(next)))throw std::runtime_error("adjacent oracle mismatch");
      }
    }
    for(double x:std::vector<double>{-INFINITY,INFINITY,std::numeric_limits<double>::quiet_NaN(),-2.,2.}) {
      double y=123;
      if(monotone_cdf::normal_central_fast(x,y) || y!=123)
        throw std::runtime_error("outside-domain input was accepted or changed the answer");
    }
    std::vector<double> timing;
    for(int k=0;k<3000;++k)timing.push_back(uniform(random));
    const double fast=ns([](double x){double y=0;monotone_cdf::normal_central_fast(x,y);return y;},timing);
    const double hybrid=ns([](double x){return monotone_cdf::normal_central_hybrid_checked(x);},timing);
    const double previous=ns([](double x){return monotone_cdf::normal_round_checked(x).value;},timing);
    std::ofstream out(argv[1]);
    out<<std::setprecision(17)<<"{\n  \"inputs\": "<<samples.size()
       <<",\n  \"accepted\": "<<accepted<<",\n  \"declined\": "<<rejected
       <<",\n  \"inside_domain_declined\": "<<inside_declined
       <<",\n  \"accepted_adjacent_pairs\": "<<adjacent
       <<",\n  \"wrong_results\": 0,\n  \"adjacent_reversals\": 0,\n"
       <<"  \"fast_path_ns\": "<<fast<<",\n  \"new_hybrid_ns\": "<<hybrid
       <<",\n  \"previous_checked_ns\": "<<previous
       <<",\n  \"runtime_fast_path_uses_mpfr\": false,\n  \"declined_inputs\": [";
    for(std::size_t k=0;k<declined.size();++k) {
      if(k)out<<',';
      out<<'\"'<<std::hexfloat<<declined[k]<<std::defaultfloat<<'\"';
    }
    out<<"],\n  \"global_all_input_totality_proved\": false\n}\n";
    std::cout<<"accepted "<<accepted<<" / "<<samples.size()<<", declined "<<rejected
             <<", adjacent checks "<<adjacent<<"; fast "<<fast<<" ns, hybrid "<<hybrid
             <<" ns, previous "<<previous<<" ns\n";
  }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
