// GPL-2.0-or-later. Offline proof data generator and independent endpoint check.
#include "normal.h"
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace normal_search;
static std::uint64_t bits(double x){std::uint64_t b;std::memcpy(&b,&x,8);return b;}
static double number(std::uint64_t b){double x;std::memcpy(&x,&b,8);return x;}
static std::string hex(std::uint64_t b){std::ostringstream s;s<<std::hex<<std::setw(16)<<std::setfill('0')<<b;return s.str();}
static std::string exact(mpfr_srcptr x){char* s=nullptr;mpfr_asprintf(&s,"%Ra",x);std::string r(s);mpfr_free_str(s);return r;}
struct Point {std::uint64_t rounded;unsigned precision;std::string lo,hi;};
struct Block {std::uint64_t a,b,y;};
struct Region {
  std::string name;bool negative;std::uint64_t first,end;
  std::map<std::uint64_t,Point> points;std::vector<Block> blocks;unsigned evaluated=0;
  const Point& at(std::uint64_t b){
    auto old=points.find(b);if(old!=points.end())return old->second;
    ++evaluated;Real x(2048);mpfr_set_d(x.v,negative?-number(b):number(b),MPFR_RNDN);
    for(unsigned p=128;p<=2048;p*=2){
      Interval f(p);cdf_bounds(f,x.v);const double a=mpfr_get_d(f.lo.v,MPFR_RNDN),c=mpfr_get_d(f.hi.v,MPFR_RNDN);
      if(bits(a)==bits(c)){
        Point v{bits(a),p,exact(f.lo.v),exact(f.hi.v)};
        return points.emplace(b,std::move(v)).first->second;
      }
    }
    throw std::runtime_error("Unresolved endpoint, no complete range certificate emitted");
  }
  void cover(std::uint64_t a,std::uint64_t b){ // both input endpoints included
    const auto va=at(a).rounded,vb=at(b).rounded;
    if(va==vb){
      if(!blocks.empty()&&blocks.back().b==a&&blocks.back().y==va)blocks.back().b=b+1;
      else blocks.push_back({a,b+1,va});
      return;
    }
    if(a>=b)throw std::runtime_error("Invalid monotone partition");
    const auto middle=a+(b-a)/2;cover(a,middle);cover(middle+1,b);
  }
  void write(std::ostream& out){
    cover(first,end-1);std::map<std::uint64_t,Point> used;
    for(const auto& b:blocks){used.emplace(b.a,at(b.a));used.emplace(b.b-1,at(b.b-1));}
    std::cerr<<name<<": "<<blocks.size()<<" constant intervals, "<<evaluated<<" point evaluations, "<<used.size()<<" retained endpoints\n";
    out<<"{\"name\":\""<<name<<"\",\"negative_input\":"<<(negative?"true":"false")
       <<",\"first_bits\":\""<<hex(first)<<"\",\"end_bits\":\""<<hex(end)<<"\",\"evaluated_points\":"<<evaluated<<",\"points\":{";
    bool comma=false;
    for(const auto& [key,p]:used){if(comma)out<<',';comma=true;
      out<<'"'<<hex(key)<<"\":{\"rounded_bits\":\""<<hex(p.rounded)<<"\",\"precision\":"<<p.precision
         <<",\"lo\":\""<<p.lo<<"\",\"hi\":\""<<p.hi<<"\"}";
    }
    out<<"},\"blocks\":[";comma=false;
    for(const auto& b:blocks){if(comma)out<<',';comma=true;
      out<<"{\"a\":\""<<hex(b.a)<<"\",\"b\":\""<<hex(b.b)<<"\",\"rounded_bits\":\""<<hex(b.y)<<"\"}";
    }
    out<<"]}";
  }
};

// Separate formula: sqrt(2) followed by division (not reciprocal times x).
static void independent(Interval& f,mpfr_srcptr x){
  const auto p=mpfr_get_prec(f.lo.v);Real two(p),sl(p),su(p),arg(p),zl(p),zu(p);
  mpfr_set_ui(two.v,2,MPFR_RNDN);mpfr_sqrt(sl.v,two.v,MPFR_RNDD);mpfr_sqrt(su.v,two.v,MPFR_RNDU);
  mpfr_neg(arg.v,x,MPFR_RNDN);
  mpfr_div(zl.v,arg.v,mpfr_sgn(arg.v)>=0?su.v:sl.v,MPFR_RNDD);
  mpfr_div(zu.v,arg.v,mpfr_sgn(arg.v)>=0?sl.v:su.v,MPFR_RNDU);
  mpfr_erfc(f.lo.v,zu.v,MPFR_RNDD);mpfr_erfc(f.hi.v,zl.v,MPFR_RNDU);
  mpfr_div_2ui(f.lo.v,f.lo.v,1,MPFR_RNDD);mpfr_div_2ui(f.hi.v,f.hi.v,1,MPFR_RNDU);
}
static void verify(){
  std::string raw,lo,hi;int negative;unsigned count=0;
  while(std::cin>>negative>>raw>>lo>>hi){
    Real x(4096),lower(4096),upper(4096);mpfr_set_d(x.v,negative?-number(std::stoull(raw,nullptr,16)):number(std::stoull(raw,nullptr,16)),MPFR_RNDN);
    char *end=nullptr;
    if(mpfr_strtofr(lower.v,lo.c_str(),&end,0,MPFR_RNDN)!=0||*end)throw std::runtime_error("Inexact or invalid lower endpoint parsing");
    if(mpfr_strtofr(upper.v,hi.c_str(),&end,0,MPFR_RNDN)!=0||*end)throw std::runtime_error("Inexact or invalid upper endpoint parsing");
    Interval f(512);independent(f,x.v);
    if(mpfr_cmp(lower.v,f.lo.v)>0||mpfr_cmp(f.hi.v,upper.v)>0)throw std::runtime_error("Independent 512-bit enclosure is not inside certificate");
    ++count;
  }
  std::cout<<"verified_endpoints="<<count<<'\n';
}
int main(int argc,char** argv){try{
  if(argc==2&&std::string(argv[1])=="verify"){verify();return 0;}
  if(argc!=2)throw std::runtime_error("Usage: tail-certificate.exe OUTPUT.json | verify");
  std::ofstream out(argv[1]);if(!out)throw std::runtime_error("Cannot open output");
  Region right{"right",false,bits(7.5),bits(9.)},left{"left",true,bits(38.25),bits(40.)};
  out<<"{\"schema\":1,\"regions\":[";right.write(out);out<<',';left.write(out);out<<"]}\n";
  return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
