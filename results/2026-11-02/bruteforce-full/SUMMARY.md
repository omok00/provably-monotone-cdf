# Standard normal CDF brute-force results

This is a finite search, not a proof over all binary64 inputs.

| Method | Screen+refine inputs | Wrong | Max rank distance | Deep wrong / inputs | Adjacent reversals (all tested) |
| --- | ---: | ---: | ---: | ---: | ---: |
| core_original_cutoff8 | 2,296,841 | 526,056 | 1,716 | 11,552 / 39,178 | 0 |
| core_cutoff9 | 2,296,841 | 446,526 | 1,716 | 9,868 / 39,178 | 0 |
| rounded_argument_erfc | 2,296,841 | 428,545 | 849 | 9,508 / 39,178 | 0 |
| fma_linear_correction_experimental | 2,296,841 | 144,077 | 1 | 3,159 / 39,178 | 0 |
| core_bracket_checked | 2,296,841 | 0 | 0 | 0 / 39,178 | 0 |
| mpfr_interval_checked | 2,296,841 | 0 | 0 | 0 / 39,178 | 0 |
| positive_series_checked | 0 | 0 | 0 | 0 / 39,178 | 0 |

Distinct input bit patterns: 2,290,858.
Each evaluated finite input also probes its nextafter successor for ordering.
The expensive positive-series method is tested on the deep corpus, including discovered hard cases.
Per-corpus counts, exact hex witnesses, midpoint clearance intervals, and precision probes are in JSON.
The FMA correction is an experimental first-order approximation using ordinary std::exp.
Counts include overlapping phases; use the distinct-pattern count for unique inputs.
