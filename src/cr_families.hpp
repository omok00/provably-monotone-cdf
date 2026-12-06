#pragma once
// Correctly rounded CDFs of the distribution families named in the project
// documents, using binary64 operations (and 64-bit integer operations for
// exponents and exact tie tests) only.  See docs/CR_FAMILIES.md.
//
// cdf(family, params, x) returns RN(F(x)), the binary64 number nearest to the
// exact CDF value at the exact binary64 input and parameters (ties to even),
// or throws.  A value is returned only after an exact comparison shows that a
// rigorous enclosure of F(x) lies strictly between two rounding midpoints, or
// after an exact rational computation of F(x); this is the soundness
// guarantee, and it holds for every family.  Whether the evaluator always
// returns (termination) depends on the family; families() lists the class.
#include <string>
#include <vector>

namespace crf {

enum class Termination {
  NoMidpointValues,  // F(x) is never a midpoint (transcendence or rationality theorem)
  ExactTieTest,      // wherever F(x) can be a midpoint, the exact test decides it
  TieTestBounded,    // algebraic; exact test within a size bound (see the document)
  Schanuel,          // never a midpoint if Schanuel's conjecture holds
  Open,              // whether F(x) can be a midpoint is an open problem
  Certificate,       // standard normal: exhaustive certificate (normal_cdf_cr64)
};

struct FamilyInfo {
  std::string name;
  std::vector<std::string> params;
  Termination termination;
  std::string note;
};

struct EvalInfo {
  int rounds = 0;  // enclosures computed
  int words = 0;   // words in the deciding enclosure (0: no enclosure needed)
  int hook = 0;    // exact test: 0 not run, 1 value used, 2 not a midpoint, 3 unknown
  int path = 0;    // 0 special value, 1 Ziv enclosure, 2 exact rational, 3 normal_cdf_cr64
};

const std::vector<FamilyInfo>& families();
double cdf(const std::string& family, const std::vector<double>& params, double x, EvalInfo* info = nullptr);
const char* termination_name(Termination t);

}  // namespace crf
