#include "normal_series.hpp"
#include "normal_checked.hpp"
#include <mpfr.h>
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
std::uint64_t bits(double x) { std::uint64_t u; std::memcpy(&u,&x,sizeof u); return u; }
double from_bits(std::uint64_t u) { double x; std::memcpy(&x,&u,sizeof x); return x; }
std::string hex(double x) { std::ostringstream out; out << std::hexfloat << x; return out.str(); }

double centered_erf_reference(double x) {
  mpfr_t input, two, root_l, root_u, zl, zu, lower, upper;
  mpfr_inits2(2048,input,two,root_l,root_u,zl,zu,lower,upper,(mpfr_ptr)0);
  mpfr_set_d(input,x,MPFR_RNDN); mpfr_set_ui(two,2,MPFR_RNDN);
  mpfr_sqrt(root_l,two,MPFR_RNDD); mpfr_sqrt(root_u,two,MPFR_RNDU);
  mpfr_div(zl,input,x>=0 ? root_u : root_l,MPFR_RNDD);
  mpfr_div(zu,input,x>=0 ? root_l : root_u,MPFR_RNDU);
  mpfr_erf(lower,zl,MPFR_RNDD); mpfr_erf(upper,zu,MPFR_RNDU);
  mpfr_add_ui(lower,lower,1,MPFR_RNDD); mpfr_add_ui(upper,upper,1,MPFR_RNDU);
  mpfr_div_2ui(lower,lower,1,MPFR_RNDD); mpfr_div_2ui(upper,upper,1,MPFR_RNDU);
  const double a=mpfr_get_d(lower,MPFR_RNDN), b=mpfr_get_d(upper,MPFR_RNDN);
  mpfr_clears(input,two,root_l,root_u,zl,zu,lower,upper,(mpfr_ptr)0);
  require(bits(a)==bits(b),"centered-erf reference unresolved");
  return a;
}

void selftest(const char* path) {
  std::vector<double> inputs={-40,-39.9,-38,-37.52,-37.519,-37.501,-37.5,-30,-10,-8,-4,-1,
      -0.1,-0.0,0,0.1,1,4,8,8.2,9,10,
      -0x1.2c01def39fb1cp+5, -0x1.204933f801d79p+4, 0x1.095b059d67c4cp+3,
      std::numeric_limits<double>::infinity(),-std::numeric_limits<double>::infinity()};
  for(double edge:{-40.0,9.0,-0x1p-55,0x1p-55}) {
    inputs.push_back(std::nextafter(edge,-std::numeric_limits<double>::infinity()));
    inputs.push_back(edge);
    inputs.push_back(std::nextafter(edge,std::numeric_limits<double>::infinity()));
  }
  std::mt19937_64 rng(20261102);
  std::uniform_real_distribution<double> central(-8,8), full(-40,9);
  for(unsigned i=0;i<80;++i) inputs.push_back(central(rng));
  for(unsigned i=0;i<40;++i) inputs.push_back(full(rng));
  for(unsigned i=0;i<100;++i) {
    const double x=from_bits(rng());
    if(!std::isnan(x)) inputs.push_back(x);
  }
  unsigned checked=0,adjacent=0,centered=0,max_p=0,max_terms=0;
  for(double x:inputs) {
    const auto got=monotone_cdf::normal_series_checked(x);
    const double ref=monotone_cdf::normal_round_checked(x,{false,96,4096}).value;
    require(bits(got.value)==bits(ref),"normal-series differs from directed erfc reference");
    ++checked;
    max_p=std::max(max_p,got.precision); max_terms=std::max(max_terms,got.terms);
    if(x>-40 && x<9 && centered<32) {
      require(bits(got.value)==bits(centered_erf_reference(x)),"normal-series differs from centered-erf reference");
      ++centered;
    }
    if(std::isfinite(x)) {
      const double next=std::nextafter(x,std::numeric_limits<double>::infinity());
      require(got.value<=monotone_cdf::normal_series_checked(next).value,"adjacent order reversed");
      ++adjacent;
    }
  }
  require(std::isnan(monotone_cdf::normal_series_checked(std::numeric_limits<double>::quiet_NaN()).value),
          "NaN not propagated");
  for(unsigned p:{1088u,1100u}) {
    require(bits(monotone_cdf::normal_series_checked(-39.9,{p,p}).value)==bits(0.0),
            "underflow result must be positive zero");
  }
  bool rejected=false;
  try { (void)monotone_cdf::normal_series_checked(-37.5,{128,128}); }
  catch(const std::runtime_error& e) { rejected=std::string(e.what()).find("unresolved")!=std::string::npos; }
  require(rejected,"insufficient series precision was not rejected");
  bool bad_mode=false;
  std::fesetround(FE_UPWARD);
  try { (void)monotone_cdf::normal_series_checked(1); }
  catch(const std::runtime_error&) { bad_mode=true; }
  std::fesetround(FE_TONEAREST);
  require(bad_mode,"incorrect FP mode was not rejected");
  std::ofstream out(path); require(bool(out),"cannot create normal-series report");
  out << "{\n  \"mpfr_version\": \"" << mpfr_get_version() << "\",\n"
      << "  \"input_checks\": " << checked << ",\n"
      << "  \"adjacent_pairs\": " << adjacent << ",\n"
      << "  \"centered_erf_2048_checks\": " << centered << ",\n"
      << "  \"observed_max_precision\": " << max_p << ",\n"
      << "  \"observed_max_terms\": " << max_terms << ",\n"
      << "  \"evaluation_uses_erf_or_erfc\": false,\n"
      << "  \"evaluation_assumes_core_math_correctness\": false,\n"
      << "  \"insufficient_precision_rejected\": true,\n"
      << "  \"underflow_positive_zero_checks\": 2,\n"
      << "  \"wrong_fp_mode_rejected\": true,\n"
      << "  \"all_input_successful_totality_proved\": false,\n"
      << "  \"sample_tests_are_not_an_exhaustive_proof\": true\n}\n";
  std::cout << checked << " reference matches, " << adjacent << " adjacent pairs, " << centered
            << " centered-erf references; maximum precision " << max_p << ", terms " << max_terms << '\n';
}
}

int main(int argc,char** argv) {
  try {
    require(argc>=3,"usage: normal-series eval <x> [--precision p --max-precision p] | selftest <report.json>");
    if(std::string(argv[1])=="selftest") { selftest(argv[2]); return 0; }
    require(std::string(argv[1])=="eval","unknown command");
    char* end=nullptr; const double x=std::strtod(argv[2],&end);
    require(end!=argv[2] && *end=='\0',"invalid binary64 input");
    monotone_cdf::NormalSeriesOptions options;
    for(int i=3;i<argc;i+=2) {
      require(i+1<argc,"missing precision value");
      const unsigned p=static_cast<unsigned>(std::stoul(argv[i+1]));
      if(std::string(argv[i])=="--precision") options.initial_precision=p;
      else if(std::string(argv[i])=="--max-precision") options.maximum_precision=p;
      else throw std::runtime_error("unknown option");
    }
    const auto result=monotone_cdf::normal_series_checked(x,options);
    std::cout << std::setprecision(17) << result.value << " (" << hex(result.value) << "), p="
              << result.precision << ", terms=" << result.terms << ", attempts=" << result.attempts << '\n';
    return 0;
  } catch(const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
