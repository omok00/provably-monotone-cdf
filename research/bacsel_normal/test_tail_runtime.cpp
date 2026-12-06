// Offline regression. GPL-2.0-or-later; generated runtime table is data only.
#include "../../src/normal_tail_table.hpp"
#include "normal.h"
#include <cmath>
#include <iostream>
#include <set>
#include <stdexcept>
using namespace normal_search;
static double number(std::uint64_t b){double x;std::memcpy(&x,&b,8);return x;}
static std::uint64_t bits(double x){std::uint64_t b;std::memcpy(&b,&x,8);return b;}
int main(){try{
  using namespace monotone_cdf::normal_tail_detail;
  std::set<std::uint64_t> inputs;
  auto add=[&](const Block* table,std::size_t size,std::uint64_t sign){
    for(std::size_t i=0;i<size;++i)for(auto u:{table[i].first-1,table[i].first,table[i].end-1,table[i].end})inputs.insert(u|sign);
  };
  add(right,sizeof(right)/sizeof(right[0]),0);add(left,sizeof(left)/sizeof(left[0]),1ULL<<63);
  for(double x:{0.,-0.,-1.,1.,7.49,7.5,8.,9.,38.,-38.25,-40.,1e300,-1e300})inputs.insert(bits(x));
  unsigned accepted=0,rejected=0;
  for(auto raw:inputs){
    const double x=number(raw);double answer=-123;
    const bool covered=monotone_cdf::normal_tail_certified(x,answer);
    const bool wanted=!std::isnan(x)&&(x>=7.5||x<=-38.25);
    if(covered!=wanted)throw std::runtime_error("Incorrect covered domain");
    if(!covered){if(answer!=-123)throw std::runtime_error("Miss altered output");++rejected;continue;}
    ++accepted;
    if(std::isinf(x)){if(answer!=(x<0?0.:1.))throw std::runtime_error("Infinity mismatch");continue;}
    Real input(2048);mpfr_set_d(input.v,x,MPFR_RNDN);bool verified=false;
    for(unsigned p=128;p<=2048;p*=2){
      Interval f(p);cdf_bounds(f,input.v);
      const auto lo=bits(mpfr_get_d(f.lo.v,MPFR_RNDN)),hi=bits(mpfr_get_d(f.hi.v,MPFR_RNDN));
      if(lo==hi){if(bits(answer)!=lo)throw std::runtime_error("Incorrect tail value");verified=true;break;}
    }
    if(!verified)throw std::runtime_error("Unresolved runtime regression witness");
  }
  std::cout<<"unique_input_checks="<<inputs.size()<<" accepted="<<accepted<<" rejected="<<rejected<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
