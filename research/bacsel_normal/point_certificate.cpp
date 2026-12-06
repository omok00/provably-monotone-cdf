// GPL-2.0-or-later. Offline certificates for the complete hard-input list.
#include "normal.h"
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
using namespace normal_search;
static double number(std::uint64_t b){double x;std::memcpy(&x,&b,8);return x;}
static std::uint64_t bits(double x){std::uint64_t b;std::memcpy(&b,&x,8);return b;}
static std::string hex(std::uint64_t b){std::ostringstream s;s<<std::hex<<std::setw(16)<<std::setfill('0')<<b;return s.str();}
static std::string exact(mpfr_srcptr x){char* p=nullptr;mpfr_asprintf(&p,"%Ra",x);std::string s(p);mpfr_free_str(p);return s;}
static void independent(Interval& f,mpfr_srcptr x){
  const auto p=mpfr_get_prec(f.lo.v);Real two(p),sl(p),su(p),arg(p),zl(p),zu(p);
  mpfr_set_ui(two.v,2,MPFR_RNDN);mpfr_sqrt(sl.v,two.v,MPFR_RNDD);mpfr_sqrt(su.v,two.v,MPFR_RNDU);
  mpfr_neg(arg.v,x,MPFR_RNDN);
  mpfr_div(zl.v,arg.v,mpfr_sgn(arg.v)>=0?su.v:sl.v,MPFR_RNDD);
  mpfr_div(zu.v,arg.v,mpfr_sgn(arg.v)>=0?sl.v:su.v,MPFR_RNDU);
  mpfr_erfc(f.lo.v,zu.v,MPFR_RNDD);mpfr_erfc(f.hi.v,zl.v,MPFR_RNDU);
  mpfr_div_2ui(f.lo.v,f.lo.v,1,MPFR_RNDD);mpfr_div_2ui(f.hi.v,f.hi.v,1,MPFR_RNDU);
}
int main(int argc,char** argv){try{
  const bool verifying=argc==2&&std::string(argv[1])=="verify";std::string raw;unsigned count=0;
  while(std::cin>>raw){
    if(raw.size()!=16||raw.find_first_not_of("0123456789abcdefABCDEF")!=std::string::npos)throw std::runtime_error("Invalid raw input");
    Real x(128);mpfr_set_d(x.v,number(std::stoull(raw,nullptr,16)),MPFR_RNDN);
    if(!mpfr_number_p(x.v)||mpfr_cmp_si(x.v,-40)<=0||mpfr_cmp_ui(x.v,9)>=0)throw std::runtime_error("Input outside active domain");
    if(verifying){
      unsigned p;std::string lo,hi;if(!(std::cin>>p>>lo>>hi)||p<128||p>65536)throw std::runtime_error("Invalid certificate");
      Real lower(p+256),upper(p+256);char* end=nullptr;
      if(mpfr_strtofr(lower.v,lo.c_str(),&end,0,MPFR_RNDN)!=0||*end)throw std::runtime_error("Invalid lower endpoint");
      if(mpfr_strtofr(upper.v,hi.c_str(),&end,0,MPFR_RNDN)!=0||*end)throw std::runtime_error("Invalid upper endpoint");
      Interval ref(p+256);independent(ref,x.v);
      if(mpfr_cmp(lower.v,ref.lo.v)>0||mpfr_cmp(ref.hi.v,upper.v)>0)throw std::runtime_error("Point enclosure rejected");
      ++count;continue;
    }
    bool done=false;
    for(unsigned p=128;p<=65536;p*=2){
      Interval f(p);cdf_bounds(f,x.v);const auto a=bits(mpfr_get_d(f.lo.v,MPFR_RNDN)),b=bits(mpfr_get_d(f.hi.v,MPFR_RNDN));
      if(a==b){
        std::cout<<"{\"input_bits\":\""<<raw<<"\",\"rounded_bits\":\""<<hex(a)<<"\",\"precision\":"<<p
          <<",\"lo\":\""<<exact(f.lo.v)<<"\",\"hi\":\""<<exact(f.hi.v)<<"\"}\n";
        done=true;break;
      }
    }
    if(!done)throw std::runtime_error("Unresolved candidate: no total certificate may be issued");
    ++count;
  }
  if(verifying)std::cout<<"verified_points="<<count<<'\n';
  return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
