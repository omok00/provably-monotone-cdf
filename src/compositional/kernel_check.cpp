// Diagnostic comparison of the vendored CORE-MATH binary64 kernels with MPFR.
// MPFR is asked for the 53-bit round-to-nearest result (with subnormal
// emulation), so a mismatch means one of the two libraries is wrong on this
// build. Agreement on these inputs is evidence about the build, not a proof of
// the kernels' correct-rounding contract.
#include <mpfr.h>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>

extern "C" {
double cr_exp(double);
double cr_expm1(double);
double cr_log(double);
double cr_log1p(double);
double cr_erf(double);
double cr_erfc(double);
double cr_atanpi(double);
double cr_asinpi(double);
double cr_pow(double, double);
}

namespace {
using Mp1 = int (*)(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);

std::uint64_t bits(double v) {
  std::uint64_t r;
  std::memcpy(&r, &v, 8);
  return r;
}
bool same(double a, double b) {
  if (std::isnan(a) && std::isnan(b)) return true;
  return bits(a) == bits(b);
}
double ref1(Mp1 f, double x) {
  mpfr_t a, y;
  mpfr_init2(a, 53);
  mpfr_init2(y, 53);
  mpfr_set_d(a, x, MPFR_RNDN);
  int t = f(y, a, MPFR_RNDN);
  mpfr_subnormalize(y, t, MPFR_RNDN);
  const double r = mpfr_get_d(y, MPFR_RNDN);
  mpfr_clear(a);
  mpfr_clear(y);
  return r;
}
double ref_pow(double x, double e) {
  mpfr_t a, b, y;
  mpfr_init2(a, 53);
  mpfr_init2(b, 53);
  mpfr_init2(y, 53);
  mpfr_set_d(a, x, MPFR_RNDN);
  mpfr_set_d(b, e, MPFR_RNDN);
  int t = mpfr_pow(y, a, b, MPFR_RNDN);
  mpfr_subnormalize(y, t, MPFR_RNDN);
  const double r = mpfr_get_d(y, MPFR_RNDN);
  mpfr_clear(a);
  mpfr_clear(b);
  mpfr_clear(y);
  return r;
}
bool parse(const std::string& token, double& out) {
  const char* s = token.c_str();
  char* end = nullptr;
  out = std::strtod(s, &end);
  if (end == s) return false;
  while (*end == ' ' || *end == '\t' || *end == '\r') ++end;
  return *end == 0 && !std::isnan(out);
}
struct Tally {
  std::uint64_t tested = 0, mismatches = 0;
  std::string first;
};
void report(const char* name, const char* source, const Tally& t) {
  std::printf("{\"kernel\":\"%s\",\"inputs\":\"%s\",\"tested\":%llu,\"mismatches\":%llu%s%s%s}\n",
              name, source, static_cast<unsigned long long>(t.tested),
              static_cast<unsigned long long>(t.mismatches),
              t.first.empty() ? "" : ",\"first\":\"", t.first.c_str(),
              t.first.empty() ? "" : "\"");
  std::fflush(stdout);
}
void check1(const char* name, double (*cr)(double), Mp1 mp, const std::string& wc,
            std::uint64_t random_count, std::uint64_t seed, bool& ok) {
  Tally file;
  std::ifstream in(wc);
  std::string line;
  while (std::getline(in, line)) {
    const auto hash = line.find('#');
    if (hash != std::string::npos) line.resize(hash);
    double x;
    if (!parse(line, x)) continue;
    for (double v : {x, -x}) {
      ++file.tested;
      const double got = cr(v), want = ref1(mp, v);
      if (!same(got, want)) {
        if (!file.mismatches++) {
          char buf[128];
          std::snprintf(buf, sizeof buf, "x=%a got=%a want=%a", v, got, want);
          file.first = buf;
        }
      }
    }
  }
  report(name, "worst-case-file(+negations)", file);
  Tally rnd;
  std::mt19937_64 gen(seed);
  for (std::uint64_t i = 0; i < random_count; ++i) {
    double x;
    std::uint64_t raw = gen();
    if (i & 1) {  // moderate magnitudes, where most kernels are non-trivial
      const int e = static_cast<int>(gen() % 80) - 60;
      x = std::ldexp(1.0 + static_cast<double>(raw >> 12) * 0x1p-52, e);
      if (raw & 1) x = -x;
    } else {
      std::memcpy(&x, &raw, 8);
    }
    if (std::isnan(x)) continue;
    ++rnd.tested;
    const double got = cr(x), want = ref1(mp, x);
    if (!same(got, want)) {
      if (!rnd.mismatches++) {
        char buf[128];
        std::snprintf(buf, sizeof buf, "x=%a got=%a want=%a", x, got, want);
        rnd.first = buf;
      }
    }
  }
  report(name, "random", rnd);
  ok = ok && !file.mismatches && !rnd.mismatches;
}
void check_pow(const std::string& wc, std::uint64_t random_count, bool& ok) {
  Tally file;
  std::ifstream in(wc);
  std::string line;
  while (std::getline(in, line)) {
    const auto hash = line.find('#');
    if (hash != std::string::npos) line.resize(hash);
    const auto comma = line.find(',');
    if (comma == std::string::npos) continue;
    double x, e;
    if (!parse(line.substr(0, comma), x) || !parse(line.substr(comma + 1), e)) continue;
    ++file.tested;
    const double got = cr_pow(x, e), want = ref_pow(x, e);
    if (!same(got, want)) {
      if (!file.mismatches++) {
        char buf[160];
        std::snprintf(buf, sizeof buf, "x=%a y=%a got=%a want=%a", x, e, got, want);
        file.first = buf;
      }
    }
  }
  report("pow", "worst-case-file", file);
  Tally rnd;
  std::mt19937_64 gen(20261202);
  for (std::uint64_t i = 0; i < random_count; ++i) {
    const double x = std::ldexp(1.0 + static_cast<double>(gen() >> 12) * 0x1p-52,
                                static_cast<int>(gen() % 40) - 20);
    double e = std::ldexp(1.0 + static_cast<double>(gen() >> 12) * 0x1p-52,
                          static_cast<int>(gen() % 12) - 8);
    if (gen() & 1) e = -e;
    ++rnd.tested;
    const double got = cr_pow(x, e), want = ref_pow(x, e);
    if (!same(got, want)) {
      if (!rnd.mismatches++) {
        char buf[160];
        std::snprintf(buf, sizeof buf, "x=%a y=%a got=%a want=%a", x, e, got, want);
        rnd.first = buf;
      }
    }
  }
  report("pow", "random-positive-base", rnd);
  ok = ok && !file.mismatches && !rnd.mismatches;
}
}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    std::cerr << "usage: kernel-check <worst-case-dir> [random-count]\n";
    return 2;
  }
  const std::string dir = argv[1];
  const std::uint64_t n = argc > 2 ? std::strtoull(argv[2], nullptr, 10) : 1000000;
  mpfr_set_emin(-1073);
  mpfr_set_emax(1024);
  bool ok = true;
  check1("exp", cr_exp, mpfr_exp, dir + "/exp.wc", n, 1, ok);
  check1("expm1", cr_expm1, mpfr_expm1, dir + "/expm1.wc", n, 2, ok);
  check1("log", cr_log, mpfr_log, dir + "/log.wc", n, 3, ok);
  check1("log1p", cr_log1p, mpfr_log1p, dir + "/log1p.wc", n, 4, ok);
  check1("erf", cr_erf, mpfr_erf, dir + "/erf.wc", n, 5, ok);
  check1("erfc", cr_erfc, mpfr_erfc, dir + "/erfc.wc", n, 6, ok);
  check1("atanpi", cr_atanpi, mpfr_atanpi, dir + "/atanpi.wc", n, 7, ok);
  check1("asinpi", cr_asinpi, mpfr_asinpi, dir + "/asinpi.wc", n, 8, ok);
  check_pow(dir + "/pow.wc", n, ok);
  std::printf("{\"all_match\":%s}\n", ok ? "true" : "false");
  return ok ? 0 : 1;
}
