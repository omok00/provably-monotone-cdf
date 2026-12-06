// Heuristic pre-screen only: the separate CDF harness certifies selected cases.
#include "sqrt2_rounding.hpp"
#include <omp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

int main(int argc,char** argv){try{
  if(argc!=4)throw std::runtime_error("usage: normal-transform-scan count inputs.bin metadata.json");
  const auto count=std::stoull(argv[1]);
  const double center=-0x1.2c01def39fb1cp+5;
  std::uint64_t start;std::memcpy(&start,&center,8);
  std::vector<std::uint64_t> selected;
  constexpr double hi=0x1.6a09e667f3bcdp-1,lo=-0x1.bdd3413b26456p-55;
#pragma omp parallel num_threads(4)
  {
    std::vector<std::uint64_t> local;
#pragma omp for schedule(static)
    for(std::uint64_t j=0;j<count;++j){
      const auto b=start+j;double x;std::memcpy(&x,&b,8);
      const double q=monotone_cdf::divide_sqrt2_exact(x).rounded;
      const double t=hi*x;
      const double residual=(t-q)+(std::fma(hi,x,-t)+lo*x);
      // Throughout this short range the quotient's binade has spacing 2^-48.
      if(std::abs(residual)>=0.4999*0x1p-48)local.push_back(b);
    }
#pragma omp critical
    selected.insert(selected.end(),local.begin(),local.end());
  }
  std::sort(selected.begin(),selected.end());
  std::ofstream out(argv[2],std::ios::binary);
  if(!out)throw std::runtime_error("cannot write scan inputs");
  const unsigned char group=28;
  for(auto b:selected){out.write(reinterpret_cast<const char*>(&group),1);
    out.write(reinterpret_cast<const char*>(&b),8);}
  std::ofstream meta(argv[3]);
  if(!meta)throw std::runtime_error("cannot write scan metadata");
  meta<<"{\"input_patterns_prescreened\":"<<count<<",\"selected_for_cdf_comparison\":"<<selected.size()
      <<",\"raw_first\":\"0x"<<std::hex<<start<<"\",\"raw_last\":\"0x"<<(start+count-1)
      <<"\",\"heuristic_filter\":true,\"all_prescreened_cdfs_evaluated\":false}\n";
  std::cout<<std::dec<<count<<" transform patterns scanned; "<<selected.size()<<" CDF candidates\n";
  return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
