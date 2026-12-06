import CdfProof.Rounding
import CdfProof.Sqrt2
import CdfProof.IntegerBounds
import CdfProof.Intervals
import CdfProof.Halving
import CdfProof.Budget
import CdfProof.Midpoint
import CdfProof.Cdf
import CdfProof.Search
import CdfProof.HardCases
import CdfProof.Slz
import CdfProof.ConsistentRounding
import CdfProof.Cr64
import CdfProof.CrFamilies

/- The trusted-axiom audit is emitted into the reproducible build log.
All nonlogical library/C++ contracts appear as theorem parameters.
This is not an end-to-end verification of binary64 machine code. -/
#print axioms CdfProof.nearest_rounding_monotone
#print axioms CdfProof.interval_rounding_sound
#print axioms CdfProof.interior_cell_rounds
#print axioms CdfProof.divide_sqrt_two_lt_iff
#print axioms CdfProof.rational_divide_sqrt_two_ne_midpoint
#print axioms CdfProof.aligned_shift_fits
#print axioms CdfProof.scaled_lt_of_top_lt
#print axioms CdfProof.mpfr_acceptance_sound
#print axioms CdfProof.normal_mpfr_acceptance_sound
#print axioms CdfProof.local_normal_interval_rounding_sound
#print axioms CdfProof.successful_normal_values_monotone
#print axioms CdfProof.boundary_half_correct
#print axioms CdfProof.even_subnormal_half_correct
#print axioms CdfProof.cpp_precision_update_matches
#print axioms CdfProof.shrinking_midpoint_bracket_never_accepts
#print axioms CdfProof.rounded_probability_cdf_monotone
#print axioms CdfProof.bracketSearch_correct
#print axioms CdfProof.Consistent.out_mono
#print axioms CdfProof.Consistent.out_faithful
#print axioms CdfProof.Consistent.out_nearest
#print axioms CdfProof.Consistent.select_unique
#print axioms CdfProof.Consistent.bisect_threshold
#print axioms CdfProof.Consistent.decideMid_sound
#print axioms CdfProof.Cr64.inBall_mul
#print axioms CdfProof.Cr64.inBall_inv
#print axioms CdfProof.Cr64.inBall_inv_sqrt
#print axioms CdfProof.Cr64.up_sound_binary64
#print axioms CdfProof.Cr64.down_sound_binary64
#print axioms CdfProof.Cr64.renorm_pass_sum
#print axioms CdfProof.Cr64.divRem_invariant
#print axioms CdfProof.Cr64.series_enclosure
#print axioms CdfProof.Cr64.mills_bracket
#print axioms CdfProof.Cr64.cf_enclosure
#print axioms CdfProof.Cr64.hornerExp_taylor
#print axioms CdfProof.Cr64.exp_taylor_two
#print axioms CdfProof.Cr64.exp_range_reduction
#print axioms CdfProof.Cr64.log_two_tail
#print axioms CdfProof.Cr64.pi_machin
#print axioms CdfProof.Cr64.arctan_tail
#print axioms CdfProof.Cr64.decide_sound
#print axioms CdfProof.Cr64.final_width
#print axioms CdfProof.Cr64.final_phase_meets_no_midpoint
#print axioms CdfProof.CrFamilies.ziv_decides
#print axioms CdfProof.CrFamilies.decision_sound
#print axioms CdfProof.CrFamilies.no_decision_at_midpoint
#print axioms CdfProof.CrFamilies.exact_value_sound
#print axioms CdfProof.CrFamilies.IsMidpoint.den_eq
#print axioms CdfProof.CrFamilies.irrational_ne_midpoint
#print axioms CdfProof.CrFamilies.odd_over_two_pow_rational
#print axioms CdfProof.CrFamilies.tail_le_ratio
#print axioms CdfProof.CrFamilies.odd_pow_add_pow_eq_two_pow
#print axioms CdfProof.CrFamilies.odd_pow_add_pow_two_pow_trivial
#print axioms CdfProof.CrFamilies.even_pow_add_pow_two_pow_trivial
