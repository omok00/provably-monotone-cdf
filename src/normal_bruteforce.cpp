// Research harness: samples and finite consecutive ranges, NOT a global proof.
#include "normal_checked.hpp"
#include "normal_series.hpp"
#include "sqrt2_rounding.hpp"
#include "table.hpp"
#include <mpfr.h>
#include <omp.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

extern "C" double cr_erfc(double);
namespace {
constexpr std::size_t method_count=7, corpus_count=32;
const char* names[method_count]={"core_original_cutoff8", "core_cutoff9",
  "rounded_argument_erfc", "fma_linear_correction_experimental",
  "core_bracket_checked", "mpfr_interval_checked", "positive_series_checked"};
std::uint64_t bits(double x) { std::uint64_t u; std::memcpy(&u,&x,8); return u; }
double value(std::uint64_t u) { double x; std::memcpy(&x,&u,8); return x; }
std::string hex(double x) { std::ostringstream o; o<<std::hexfloat<<x; return o.str(); }
std::string json(const std::string& s) {
  std::string r="\"";
  for(char c:s) { if(c=='"'||c=='\\') r+='\\'; if(c=='\n')r+="\\n"; else r+=c; }
  return r+'"';
}
void need(bool ok,const char* m) { if(!ok)throw std::runtime_error(m); }
struct Mp { mpfr_t v; explicit Mp(unsigned p){mpfr_init2(v,p);} ~Mp(){mpfr_clear(v);} };
struct Case { double x; unsigned char corpus; };
struct Ref { double y, clearance_lo, clearance_hi; unsigned precision; };

// Cached directed enclosure; erfc reciprocal-sqrt formula. Each rounded
// reference must be decided by both endpoints, not a high-precision point guess.
class Oracle {
  unsigned p=128;
  Mp two,rl,ru,input,zl,zu,lo,hi,a,b,midlo,midhi,d1,d2,gap;
 public:
  Oracle():two(p),rl(p),ru(p),input(p),zl(p),zu(p),lo(p),hi(p),a(p),b(p),
           midlo(p),midhi(p),d1(p),d2(p),gap(p) { constants(); }
  void constants(){mpfr_set_ui(two.v,2,MPFR_RNDN);
    mpfr_rec_sqrt(rl.v,two.v,MPFR_RNDD);mpfr_rec_sqrt(ru.v,two.v,MPFR_RNDU);}
  void precision(unsigned n) {
    p=n;
    for(auto* t:{&two,&rl,&ru,&input,&zl,&zu,&lo,&hi,&a,&b,&midlo,&midhi,&d1,&d2,&gap})
      mpfr_set_prec(t->v,p);
    constants();
  }
  Ref operator()(double x) {
    if(x<=-40)return{0,0,1,0};
    if(x>=9)return{1,0,1,0};
    if(std::abs(x)<=0x1p-55)return{0.5,0,1,0};
    if(p!=128)precision(128);
    double y;
    for(;;){
      mpfr_set_d(input.v,-x,MPFR_RNDN);
      mpfr_mul(zl.v,input.v,x<=0?rl.v:ru.v,MPFR_RNDD);
      mpfr_mul(zu.v,input.v,x<=0?ru.v:rl.v,MPFR_RNDU);
      mpfr_erfc(lo.v,zu.v,MPFR_RNDD);mpfr_erfc(hi.v,zl.v,MPFR_RNDU);
      mpfr_div_2ui(lo.v,lo.v,1,MPFR_RNDD);mpfr_div_2ui(hi.v,hi.v,1,MPFR_RNDU);
      y=mpfr_get_d(lo.v,MPFR_RNDN);
      if(bits(y)==bits(mpfr_get_d(hi.v,MPFR_RNDN)))break;
      need(p<4096,"reference unresolved at 4096 bits");precision(2*p);
    }
    const double pred=std::nextafter(y,-std::numeric_limits<double>::infinity());
    const double succ=std::nextafter(y,std::numeric_limits<double>::infinity());
    mpfr_set_d(a.v,pred,MPFR_RNDN);mpfr_set_d(b.v,y,MPFR_RNDN);
    need(mpfr_add(midlo.v,a.v,b.v,MPFR_RNDN)==0,"lower midpoint must be exact");
    mpfr_div_2ui(midlo.v,midlo.v,1,MPFR_RNDN);
    mpfr_set_d(a.v,succ,MPFR_RNDN);
    need(mpfr_add(midhi.v,a.v,b.v,MPFR_RNDN)==0,"upper midpoint must be exact");
    mpfr_div_2ui(midhi.v,midhi.v,1,MPFR_RNDN);
    mpfr_set_d(gap.v,std::min(y-pred,succ-y),MPFR_RNDN);
    mpfr_sub(d1.v,lo.v,midlo.v,MPFR_RNDD);mpfr_sub(d2.v,midhi.v,hi.v,MPFR_RNDD);
    mpfr_min(a.v,d1.v,d2.v,MPFR_RNDD);mpfr_div(a.v,a.v,gap.v,MPFR_RNDD);
    mpfr_sub(d1.v,hi.v,midlo.v,MPFR_RNDU);mpfr_sub(d2.v,midhi.v,lo.v,MPFR_RNDU);
    mpfr_min(b.v,d1.v,d2.v,MPFR_RNDU);mpfr_div(b.v,b.v,gap.v,MPFR_RNDU);
    return{y,mpfr_get_d(a.v,MPFR_RNDD),mpfr_get_d(b.v,MPFR_RNDU),p};
  }
};

struct Result { double y; unsigned p=0, terms=0; int path=0; };
Result evaluate(unsigned method,double x) {
  if(method==0)return{monotone_cdf::normal_core(x)};
  if(method==4||method==5) {
    auto r=monotone_cdf::normal_round_checked(x,{method==4,96,4096});
    return{r.value,r.precision,0,static_cast<int>(r.path)};
  }
  if(method==6) {auto r=monotone_cdf::normal_series_checked(x);return{r.value,r.precision,r.terms};}
  if(x<=-40)return{0};
  if(x>=9)return{1};
  if(std::abs(x)<=0x1p-55)return{0.5};
  if(method==1)return{0.5*cr_erfc(-0x1.6a09e667f3bcdp-1*x)};
  if(method==2)return{0.5*cr_erfc(-monotone_cdf::divide_sqrt2_exact(x).rounded)};
  // Experimental: hi+lo approximates x/sqrt(2); apply first-order erfc
  // correction. cr_erfc still discards its own rounding residual. std::exp
  // is an ordinary libm dependency. No correctness/monotonicity guarantee.
  constexpr double ch=0x1.6a09e667f3bcdp-1,cl=-0x1.bdd3413b26456p-55;
  constexpr double inv_sqrt_pi=0x1.20dd750429b6dp-1;
  const double t=ch*x,delta=std::fma(ch,x,-t)+cl*x;
  const double base=0.5*cr_erfc(-t);
  const double slope=inv_sqrt_pi*std::exp(-t*t);
  return{std::clamp(std::fma(delta,slope,base),0.0,1.0)};
}
struct Witness {double x=0,got=0,ref=0;std::uint64_t distance=0;};
struct Reversal {double x,y,next;};
struct Counts {
  std::uint64_t calls=0,wrong=0,unresolved=0,unexpected=0,invalid=0,adjacent=0,reversed=0;
  std::array<std::uint64_t,3> paths{};
  std::array<std::uint64_t,8> histogram{};
  std::array<std::uint64_t,corpus_count> corpus_calls{},corpus_wrong{};
  unsigned max_p=0,max_terms=0;
  Witness worst;
  std::vector<Witness> examples;
  std::vector<Reversal> reversals;
  std::string error;
  void add(const Counts& v) {
    calls+=v.calls;wrong+=v.wrong;unresolved+=v.unresolved;unexpected+=v.unexpected;
    invalid+=v.invalid;adjacent+=v.adjacent;reversed+=v.reversed;
    for(unsigned i=0;i<3;++i)paths[i]+=v.paths[i];
    for(unsigned i=0;i<8;++i)histogram[i]+=v.histogram[i];
    for(unsigned i=0;i<corpus_count;++i){corpus_calls[i]+=v.corpus_calls[i];corpus_wrong[i]+=v.corpus_wrong[i];}
    max_p=std::max(max_p,v.max_p);max_terms=std::max(max_terms,v.max_terms);
    if(v.worst.distance>worst.distance)worst=v.worst;
    for(auto w:v.examples)if(examples.size()<12)examples.push_back(w);
    for(auto w:v.reversals)if(reversals.size()<12)reversals.push_back(w);
    if(error.empty())error=v.error;
  }
};
struct Hard {double x,lo,hi,ref;unsigned p;};
void trim(std::vector<Hard>& v) {
  std::sort(v.begin(),v.end(),[](const Hard& a,const Hard& b){
    return a.lo!=b.lo?a.lo<b.lo:bits(a.x)<bits(b.x);});
  v.erase(std::unique(v.begin(),v.end(),[](const Hard&a,const Hard&b){return bits(a.x)==bits(b.x);}),v.end());
  if(v.size()>128)v.resize(128);
}
void check(Counts& c,unsigned method,Case input,Ref ref) {
  ++c.calls;++c.corpus_calls[input.corpus];
  try {
    const auto r=evaluate(method,input.x);
    c.max_p=std::max(c.max_p,r.p);c.max_terms=std::max(c.max_terms,r.terms);
    if(method==4||method==5)++c.paths[r.path];
    if(!std::isfinite(r.y)||r.y<0||r.y>1||std::signbit(r.y)) {
      ++c.invalid;return;
    }
    const auto distance=bits(r.y)>bits(ref.y)?bits(r.y)-bits(ref.y):bits(ref.y)-bits(r.y);
    const unsigned bin=distance==0?0:distance==1?1:distance<=4?2:distance<=16?3:
                       distance<=64?4:distance<=256?5:distance<=1024?6:7;
    ++c.histogram[bin];
    if(distance){
      ++c.wrong;++c.corpus_wrong[input.corpus];
      Witness w{input.x,r.y,ref.y,distance};
      if(c.examples.size()<12)c.examples.push_back(w);
      if(distance>c.worst.distance)c.worst=w;
    }
    if(std::isfinite(input.x)){
      const double next=std::nextafter(input.x,std::numeric_limits<double>::infinity());
      const auto nr=evaluate(method,next);++c.adjacent;
      c.max_p=std::max(c.max_p,nr.p);c.max_terms=std::max(c.max_terms,nr.terms);
      if(r.y>nr.y){++c.reversed;if(c.reversals.size()<12)c.reversals.push_back({input.x,r.y,nr.y});}
    }
  } catch(const std::exception& e){
    if(std::string(e.what()).find("unresolved")!=std::string::npos)++c.unresolved;
    else {++c.unexpected;if(c.error.empty())c.error=e.what();}
  }
}

// Independent formula for deep validation: sqrt/divide then centered erf.
double independent_reference(double x) {
  if(x<=-40)return 0;
  if(x>=9)return 1;
  Mp input(2048),two(2048),rl(2048),ru(2048),lo(2048),hi(2048);
  mpfr_set_d(input.v,x,MPFR_RNDN);mpfr_set_ui(two.v,2,MPFR_RNDN);
  mpfr_sqrt(rl.v,two.v,MPFR_RNDD);mpfr_sqrt(ru.v,two.v,MPFR_RNDU);
  mpfr_div(lo.v,input.v,x>=0?ru.v:rl.v,MPFR_RNDD);
  mpfr_div(hi.v,input.v,x>=0?rl.v:ru.v,MPFR_RNDU);
  mpfr_erf(lo.v,lo.v,MPFR_RNDD);mpfr_erf(hi.v,hi.v,MPFR_RNDU);
  mpfr_add_ui(lo.v,lo.v,1,MPFR_RNDD);mpfr_add_ui(hi.v,hi.v,1,MPFR_RNDU);
  mpfr_div_2ui(lo.v,lo.v,1,MPFR_RNDD);mpfr_div_2ui(hi.v,hi.v,1,MPFR_RNDU);
  const double a=mpfr_get_d(lo.v,MPFR_RNDN),b=mpfr_get_d(hi.v,MPFR_RNDN);
  need(bits(a)==bits(b),"independent 2048-bit centered-erf reference unresolved");return a;
}
void witness(std::ostream& o,Witness w){o<<"{\"x\":"<<json(hex(w.x))<<",\"got\":"<<json(hex(w.got))
  <<",\"reference\":"<<json(hex(w.ref))<<",\"rank_distance\":"<<w.distance<<'}';}
}

int main(int argc,char** argv){try{
  need(argc==6,"usage: normal-bruteforce inputs.bin report.json screen|deep threads progress-step");
  monotone_cdf::check_fp_environment();
  need(mpfr_buildopt_tls_p()!=0,"parallel MPFR requires TLS support");
  const bool deep=std::string(argv[3])=="deep";
  need(deep||std::string(argv[3])=="screen","unknown mode");
  const int threads=std::stoi(argv[4]);need(threads>=1&&threads<=12,"invalid threads");
  const unsigned step=static_cast<unsigned>(std::stoul(argv[5]));need(step>0,"invalid progress step");
  std::ifstream in(argv[1],std::ios::binary);need(bool(in),"cannot open input corpus");
  std::vector<Case> inputs;unsigned char group;std::uint64_t raw;
  while(in.read(reinterpret_cast<char*>(&group),1)){
    need(bool(in.read(reinterpret_cast<char*>(&raw),8)),"truncated corpus");
    need(group<corpus_count,"invalid corpus id");need(!std::isnan(value(raw)),"NaN in comparison corpus");
    inputs.push_back({value(raw),group});
  }
  need(!inputs.empty(),"empty input corpus");
  std::array<Counts,method_count> total;std::vector<Hard> hard;
  std::array<std::uint64_t,corpus_count> corpus_sizes{};
  for(auto c:inputs)++corpus_sizes[c.corpus];
  std::atomic<std::uint64_t> done{0},oracle_failures{0};std::mutex output_lock;
  unsigned max_oracle_p=0;const auto start=std::chrono::steady_clock::now();
#pragma omp parallel num_threads(threads)
  {
    Oracle oracle;std::array<Counts,method_count> local;std::vector<Hard> closest;unsigned max_p=0;
#pragma omp for schedule(static)
    for(std::size_t i=0;i<inputs.size();++i){
      const Case c=inputs[i];
      try{
        const Ref ref=oracle(c.x);max_p=std::max(max_p,ref.precision);
        if(ref.precision && ref.clearance_lo>0 &&
           (closest.size()<128||ref.clearance_lo<closest.back().lo)){
          closest.push_back({c.x,ref.clearance_lo,ref.clearance_hi,ref.y,ref.precision});
          trim(closest);
        }
        for(unsigned m=0;m<(deep?7u:6u);++m)check(local[m],m,c,ref);
      } catch(const std::exception& e){
        ++oracle_failures;std::lock_guard<std::mutex> lock(output_lock);
        std::cerr<<"reference failure "<<hex(c.x)<<": "<<e.what()<<'\n';
      }
      const auto n=++done;
      if(n%step==0||n==inputs.size()){
        std::lock_guard<std::mutex> lock(output_lock);
        std::cout<<n<<'/'<<inputs.size()<<" inputs ("<<std::fixed<<std::setprecision(1)
          <<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<" s)\n"<<std::flush;
      }
    }
#pragma omp critical
    {for(unsigned m=0;m<method_count;++m)total[m].add(local[m]);
     hard.insert(hard.end(),closest.begin(),closest.end());max_oracle_p=std::max(max_oracle_p,max_p);}
    mpfr_free_cache();
  }
  trim(hard);unsigned independent_checks=0,precision_probes=0;
  std::array<unsigned,5> grid_failures{};const std::array<unsigned,5> grid{53,64,80,96,128};
  if(deep){
    for(const auto& h:hard){
      need(bits(independent_reference(h.x))==bits(h.ref),"independent reference disagrees");
      ++independent_checks;
      for(unsigned j=0;j<grid.size();++j){
        ++precision_probes;
        try{const auto v=monotone_cdf::normal_round_checked(h.x,{false,grid[j],grid[j]});
          need(bits(v.value)==bits(h.ref),"fixed-precision result disagrees");}
        catch(const std::runtime_error& e){if(std::string(e.what()).find("unresolved")==std::string::npos)throw;
          ++grid_failures[j];}
      }
    }
  }
  std::ofstream out(argv[2]);need(bool(out),"cannot create report");out<<std::setprecision(17);
  out<<"{\n\"mode\":"<<json(deep?"deep":"screen")<<",\"mpfr_version\":"<<json(mpfr_get_version())
    <<",\"threads\":"<<threads<<",\"input_evaluations\":"<<inputs.size()
    <<",\"oracle_failures\":"<<oracle_failures<<",\"max_oracle_precision\":"<<max_oracle_p
    <<",\"independent_2048_erf_checks\":"<<independent_checks
    <<",\"fixed_precision_probes\":"<<precision_probes
    <<",\"elapsed_seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()
    <<",\"global_proof\":false,\n\"methods\":[\n";
  bool errors=oracle_failures!=0;
  for(unsigned m=0;m<(deep?7u:6u);++m){const auto& c=total[m];if(m)out<<",\n";
    out<<"{\"name\":"<<json(names[m])<<",\"calls\":"<<c.calls<<",\"wrong\":"<<c.wrong
      <<",\"unresolved\":"<<c.unresolved<<",\"unexpected_errors\":"<<c.unexpected
      <<",\"invalid_results\":"<<c.invalid<<",\"adjacent_pairs\":"<<c.adjacent
      <<",\"adjacent_reversals\":"<<c.reversed<<",\"max_precision\":"<<c.max_p
      <<",\"max_terms\":"<<c.max_terms<<",\"error\":"<<json(c.error)<<",\"worst\":";
    witness(out,c.worst);out<<",\"histogram\":[";
    for(unsigned j=0;j<8;++j){if(j)out<<',';out<<c.histogram[j];}out<<"],\"paths\":[";
    for(unsigned j=0;j<3;++j){if(j)out<<',';out<<c.paths[j];}out<<"],\"corpora\":[";
    bool comma=false;for(unsigned j=0;j<corpus_count;++j)if(corpus_sizes[j]){
      if(comma)out<<',';
      comma=true;out<<"{\"id\":"<<j<<",\"calls\":"<<c.corpus_calls[j]
        <<",\"wrong\":"<<c.corpus_wrong[j]<<'}';}out<<"],\"examples\":[";
    for(unsigned j=0;j<c.examples.size();++j){if(j)out<<',';witness(out,c.examples[j]);}out<<"],\"reversal_examples\":[";
    for(unsigned j=0;j<c.reversals.size();++j){if(j)out<<',';auto r=c.reversals[j];
      out<<"{\"x\":"<<json(hex(r.x))<<",\"value\":"<<json(hex(r.y))<<",\"next_value\":"<<json(hex(r.next))<<'}';}
    out<<"]}";
    errors=errors||c.unexpected||c.invalid||(m>=4&&(c.wrong||c.unresolved||c.reversed));
  }
  out<<"],\n\"hardest_inputs\":[";
  for(unsigned j=0;j<hard.size();++j){if(j)out<<',';auto h=hard[j];
    out<<"{\"x\":"<<json(hex(h.x))<<",\"reference\":"<<json(hex(h.ref))
      <<",\"clearance_ulp_lower\":"<<h.lo<<",\"clearance_ulp_upper\":"<<h.hi
      <<",\"reference_precision\":"<<h.p<<'}';}
  out<<"],\"precision_grid\":[";
  for(unsigned j=0;j<grid.size();++j){if(j)out<<',';out<<"{\"precision\":"<<grid[j]
    <<",\"unresolved\":"<<grid_failures[j]<<",\"calls\":"<<(deep?hard.size():0)<<'}';}
  out<<"]\n}\n";out.close();
  return errors?2:0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
