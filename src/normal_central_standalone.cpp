#include "normal_central_fast.hpp"
#include <cfenv>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>

int main(int argc,char** argv) {
  static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits==53);
  if(argc!=2){std::cerr<<"usage: normal-central-only x\n";return 1;}
  if(std::fegetround()!=FE_TONEAREST){std::cerr<<"requires nearest/ties-even\n";return 1;}
  volatile double minimum=0x1p-1022,least=0x1p-1074;
  if(minimum*0.5!=0x1p-1023 || least*2!=0x1p-1073) {
    std::cerr<<"requires gradual underflow and subnormal inputs\n";return 1;
  }
  char* end=nullptr;const double x=std::strtod(argv[1],&end);
  if(end==argv[1] || *end!='\0'){std::cerr<<"invalid input\n";return 1;}
  double answer;
  if(!monotone_cdf::normal_central_fast(x,answer)) {
    std::cout<<"UNRESOLVED: no value returned\n";return 2;
  }
  std::cout<<std::hexfloat<<answer<<'\n';
}
