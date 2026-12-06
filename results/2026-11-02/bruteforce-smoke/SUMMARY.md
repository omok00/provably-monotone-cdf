# Standard normal CDF brute-force results

This is a finite search, not a proof over all binary64 inputs.

| Method | Screen+refine inputs | Wrong | Max rank distance | Deep wrong / inputs | Adjacent reversals (all tested) |
| --- | ---: | ---: | ---: | ---: | ---: |
| core_original_cutoff8 | 662 | 232 | 1,716 | 1,995 / 3,502 | 0 |
| core_cutoff9 | 662 | 193 | 1,716 | 1,624 / 3,502 | 0 |
| rounded_argument_erfc | 662 | 187 | 841 | 1,574 / 3,502 | 0 |
| fma_linear_correction_experimental | 662 | 51 | 1 | 480 / 3,502 | 0 |
| core_bracket_checked | 662 | 0 | 0 | 0 / 3,502 | 0 |
| mpfr_interval_checked | 662 | 0 | 0 | 0 / 3,502 | 0 |
| positive_series_checked | 0 | 0 | 0 | 0 / 3,502 | 0 |

Distinct input bit patterns: 3,835.
Each evaluated finite input also probes its nextafter successor for ordering.
The expensive positive-series method is tested on the deep corpus, including discovered hard cases.
Per-corpus counts, exact hex witnesses, midpoint clearance intervals, and precision probes are in JSON.
The FMA correction is an experimental first-order approximation using ordinary std::exp.
Counts include overlapping phases; use the distinct-pattern count for unique inputs.
