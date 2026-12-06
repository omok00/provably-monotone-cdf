#include "../../src/normal_checked_with_tails.hpp"
#include "../../src/table.hpp"
#include <cmath>
#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace monotone_cdf;
static std::uint64_t bits(double x){std::uint64_t b;std::memcpy(&b,&x,8);return b;}
int main(){try{
  check_fp_environment();unsigned count=0,tail=0;
  const double infinity=std::numeric_limits<double>::infinity();
  NormalRoundOptions options;options.use_core=false;
  for(double x:{-infinity,-40.,-38.5,-38.25,-38.,-1.,-0.,0.,1.,7.,7.5,8.,9.,infinity}){
    const auto got=normal_round_checked_with_tails(x,options),ref=normal_round_checked(x,options);
    if(bits(got.value)!=bits(ref.value))throw std::runtime_error("Wrapper mismatch");
    if(x>=7.5||x<=-38.25){
      if(got.path!=NormalRoundPath::special||got.interval_attempts!=0||got.precision!=0)
        throw std::runtime_error("Tail should not call MPFR runtime");
      ++tail;
    }
    ++count;
  }
  for(double x:{-40.,8.}){
    auto bad=options;bad.maximum_precision=0;bool rejected=false;
    try{normal_round_checked_with_tails(x,bad);}catch(const std::exception&){rejected=true;}
    if(!rejected)throw std::runtime_error("Invalid options accepted");++count;
  }
  if(!std::isnan(normal_round_checked_with_tails(std::numeric_limits<double>::quiet_NaN(),options).value))
    throw std::runtime_error("NaN policy mismatch");++count;
  std::cout<<"integration_checks="<<count<<" tail_fast_paths="<<tail<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
