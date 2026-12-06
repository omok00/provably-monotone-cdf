# Compositional monotone CDFs: measured summary

Run 2026-12-02. Certification = variance-calculus derivation by `monocdf`. The remaining columns are measurements on sampled inputs: zero reversals is a diagnostic, not the proof, and the ULP errors are observed maxima, not bounds.

| instance | junctions | adjacent pairs | reversals | max ULP err (bulk) | max ULP err (any magnitude) | ns/call |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `uniform(0.0, 1.0)` | 2 | 30717825 | 0 | 0 | 0 | 2.33 |
| `uniform(-2.5, 7.3)` | 2 | 30717850 | 0 | 2.12 | 1.25 | 2.16 |
| `uniform(0.1, 0.30000000000000004)` | 2 | 30717836 | 0 | 0.5 | 0.492 | 2.03 |
| `exponential(1.0)` | 1 | 30701414 | 0 | 0.5 | 0.47 | 8.78 |
| `exponential(0.5)` | 1 | 30701389 | 0 | 0.5 | 0.5 | 8.36 |
| `exponential(0.1)` | 1 | 30701416 | 0 | 1.18 | 0.838 | 8.84 |
| `exponential(3.7)` | 1 | 30701545 | 0 | 1.11 | 0.884 | 8.59 |
| `exponential(0.001)` | 1 | 30701419 | 0 | 1.02 | 0.803 | 8.29 |
| `exponential(1000.0)` | 1 | 30701381 | 0 | 1.05 | 0.907 | 9.19 |
| `logistic(0.0, 1.0)` | 1 | 30701406 | 0 | 1.63 | 1.72 | 8.0 |
| `logistic(1.5, 0.3)` | 1 | 30701316 | 0 | 38.2 | 32.9 | 12.72 |
| `logistic(-4.0, 2.75)` | 1 | 30701397 | 0 | 30.4 | 352 | 8.69 |
| `logistic(100.0, 0.01)` | 1 | 30701393 | 0 | 9.02 | 93.8 | 8.53 |
| `laplace(0.0, 1.0)` | 1 | 30701378 | 0 | 0.75 | 0.715 | 7.54 |
| `laplace(2.0, 0.7)` | 1 | 30701484 | 0 | 31.1 | 135 | 8.33 |
| `laplace(-1.25, 3.3)` | 1 | 30701351 | 0 | 31.4 | 319 | 8.23 |
| `gumbel(0.0, 1.0)` | 0 | 30685068 | 0 | 467 | 1.19 | 14.83 |
| `gumbel(0.5, 2.0)` | 0 | 30685035 | 0 | 423 | 258 | 15.55 |
| `gumbel(-3.0, 0.4)` | 0 | 30685055 | 0 | 2.38e+03 | 0.497 | 16.14 |
| `gumbel_min(0.0, 1.0)` | 0 | 30685024 | 0 | 1.26 | 0.83 | 16.21 |
| `gumbel_min(1.0, 0.6)` | 0 | 30685039 | 0 | 38.4 | 51.5 | 18.18 |
| `cauchy(0.0, 1.0)` | 1 | 30701418 | 0 | 1.12 | 1.1 | 14.21 |
| `cauchy(-2.0, 0.5)` | 1 | 30701415 | 0 | 1.13 | 1.08 | 14.48 |
| `cauchy(3.25, 4.0)` | 1 | 30701414 | 0 | 1.2 | 1.12 | 13.78 |
| `half_cauchy(1.0)` | 1 | 30701450 | 0 | 0.5 | 0.974 | 11.2 |
| `half_cauchy(0.3)` | 1 | 30701363 | 0 | 1.09 | 1.18 | 11.51 |
| `hyperbolic_secant()` | 0 | 30685134 | 0 | 49 | 18 | 15.99 |
| `normal(0.0, 1.0)` | 0 | 30685039 | 0 | 1.59e+03 | 22.9 | 371.93 |
| `normal(1.0, 2.0)` | 0 | 30685055 | 0 | 2.3e+03 | 853 | 361.56 |
| `normal(-3.5, 0.25)` | 0 | 30685022 | 0 | 1.55e+03 | 1.28e+03 | 378.96 |
| `normal(100.0, 15.0)` | 0 | 30685057 | 0 | 3.39e+03 | 87.6 | 327.32 |
| `lognormal(0.0, 1.0)` | 1 | 30701416 | 0 | 1.44e+03 | 1.19e+03 | 21.33 |
| `lognormal(0.5, 0.25)` | 1 | 30701391 | 0 | 1.43e+03 | 1.88e+03 | 50.79 |
| `lognormal(-1.0, 2.0)` | 1 | 30701408 | 0 | 144 | 1.19e+03 | 17.97 |
| `half_normal(1.0)` | 1 | 30701453 | 0 | 1.62 | 1.47 | 13.78 |
| `half_normal(2.5)` | 1 | 30701463 | 0 | 2.24 | 2.19 | 13.59 |
| `rayleigh(1.0)` | 1 | 30701416 | 0 | 1.19 | 0.96 | 8.45 |
| `rayleigh(0.37)` | 1 | 30701518 | 0 | 2.43 | 1.65 | 8.74 |
| `rayleigh(12.5)` | 1 | 30701410 | 0 | 2.2 | 1.89 | 9.86 |
| `weibull(0.5, 1.0)` | 1 | 30701459 | 0 | 1.31 | 0.932 | 37.82 |
| `weibull(1.5, 1.0)` | 1 | 30701362 | 0 | 1.21 | 0.94 | 35.74 |
| `weibull(3.0, 2.0)` | 1 | 30701381 | 0 | 1.28 | 0.718 | 31.95 |
| `weibull(0.8, 0.1)` | 1 | 30701376 | 0 | 1.47 | 1.18 | 30.13 |
| `frechet(1.0, 1.0)` | 1 | 30701509 | 0 | 467 | 438 | 29.31 |
| `frechet(2.5, 1.0)` | 1 | 30701369 | 0 | 1.25e+03 | 1.18e+03 | 34.7 |
| `frechet(0.7, 3.0)` | 1 | 30701363 | 0 | 701 | 440 | 29.03 |
| `pareto(1.0, 2.5)` | 1 | 30701419 | 0 | 1.45 | 1.01 | 18.26 |
| `pareto(0.3, 1.0)` | 1 | 30701371 | 0 | 2.01 | 1.17 | 19.06 |
| `pareto(10.0, 4.2)` | 1 | 30701424 | 0 | 1.68 | 1.37 | 32.91 |
| `lomax(2.5, 1.0)` | 1 | 30701471 | 0 | 1.59 | 1.43 | 17.92 |
| `lomax(0.9, 3.0)` | 1 | 30701423 | 0 | 1.87 | 1.44 | 18.31 |
| `log_logistic(1.0, 3.0)` | 1 | 30701420 | 0 | 3.09 | 1.54 | 23.17 |
| `log_logistic(2.0, 0.8)` | 1 | 30701470 | 0 | 1.69 | 1.21 | 22.84 |
| `log_logistic(0.5, 8.0)` | 1 | 30701428 | 0 | 7.09 | 3.73 | 24.59 |
| `dagum(2.0, 3.0, 1.0)` | 1 | 30701471 | 0 | 6.72 | 3.35 | 48.96 |
| `dagum(0.5, 1.5, 2.0)` | 1 | 30701397 | 0 | 1.27 | 1.02 | 60.77 |
| `burr12(2.0, 3.0)` | 1 | 30701500 | 0 | 2.11 | 1.71 | 45.41 |
| `burr12(0.7, 1.5)` | 1 | 30701410 | 0 | 2.24 | 1.74 | 40.65 |
| `gompertz(1.0, 1.0)` | 1 | 30701430 | 0 | 1.13 | 0.985 | 13.44 |
| `gompertz(0.1, 2.5)` | 1 | 30701489 | 0 | 2.64 | 1.74 | 15.83 |
| `kumaraswamy(2.0, 3.0)` | 3 | 30734126 | 0 | 2.11 | 1.55 | 49.08 |
| `kumaraswamy(0.5, 0.5)` | 3 | 30734205 | 0 | 1.76 | 1.15 | 62.25 |
| `kumaraswamy(5.0, 1.3)` | 3 | 30734179 | 0 | 2.01 | 1.1 | 43.58 |
| `power_function(2.5)` | 2 | 30717784 | 0 | 0.5 | 0.499 | 24.57 |
| `power_function(0.3)` | 2 | 30717723 | 0 | 0.5 | 0.499 | 21.06 |
| `arcsine()` | 3 | 30734210 | 0 | 1.34 | 1.1 | 25.67 |
| `levy(1.0)` | 1 | 30701451 | 0 | 1.1e+03 | 929 | 15.04 |
| `levy(0.4)` | 1 | 30701442 | 0 | 1.13e+03 | 954 | 14.74 |
| `student_t2()` | 2 | 30717741 | 0 | 3.59 | 2.06 | 3.03 |
| `triangular(0.0, 0.3, 1.0)` | 3 | 30734162 | 0 | 2.6 | 1.93 | 2.38 |
| `triangular(-1.0, 2.0, 4.5)` | 3 | 30734212 | 0 | 1.39 | 2.34 | 2.48 |
| `generalized_logistic(2.5)` | 1 | 30701412 | 0 | 4.56 | 2.89 | 37.13 |
| `generalized_logistic(0.4)` | 1 | 30701462 | 0 | 1.05 | 0.886 | 30.37 |
| `geometric(0.2)` | 1 | 30701558 | 0 | 0.56 | 0.56 | 18.49 |
| `geometric(0.03)` | 1 | 30702770 | 0 | 1.07 | 0.539 | 15.06 |
| `geometric(0.9)` | 1 | 30701485 | 0 | 0.474 | 0.0984 | 15.72 |

## Formulas the calculus rejects

| formula | checker's reason (bulk range) | adjacent pairs searched | reversals found | NaN outputs | worst drop (steps) | example x |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| `gamma_shape2_closed_form` | ((0x1.0000000000000p+0 + x) * exp(-(x))): operands vary in opposite directions (up vs down | 243890974 | 88496 | 2 | 8589934592 | `0x1.0179360ed7fffp-16` |
| `gamma_shape3_closed_form` | (exp(-(x)) * ((0x1.0000000000000p+0 + (x / 0x1.0000000000000p+0)) + ((x * x) / 0x1.0000000 | 243890896 | 1928285 | 4010155 | 8741486876726132736 | `0x1.991ba6fb2p-18` |
| `logistic_ratio_form` | (exp(x) / (0x1.0000000000000p+0 + exp(x))): operands vary in opposite directions (up vs do | 243874595 | 803197 | 7933753 | 2 | `0x1.ff44dc87bf5cbp+0` |
| `student_t2_textbook_form` | squared value varies while the other factor changes sign in (x * x) | 243874490 | 16519361 | 4 | 4368491638549381120 | `-0x1.3852687afabbcp+27` |
| `maxwell_closed_form` | ((0x1.9884533d43651p-1 * x) * exp(-((0x1.0000000000000p-1 * (x * x))))): operands vary in  | 243891090 | 6775794 | 2 | 4255901647865118720 | `0x1.827dfafcb2b8cp-26` |
| `semicircle_closed_form` | squared value varies while the other factor changes sign in (x * x) | 243907057 | 1355642 | 0 | 4363988038922010624 | `-0x1.ffffffffffaf7p-1` |
| `triangular_textbook_branches` | junction fails between x=0x1.43b8c10d7ad23p+6 (0x1.20e5fdd5719b1p-3) and x=0x1.43b8c10d7ad | 243923615 | 1 | 0 | 1 | `0x1.43b8c10d7ad23p+6` |

## Junction studies (both branches typable; only the switch can fail)

- `triangular_textbook_branches`: 40 of 1000 random parameter draws have a real order reversal at the junction.
- `normal_erfc_erf_switch_at_b`: 116 of 1000 random parameter draws have a real order reversal at the junction.

## Parameter robustness of the certified families

- `uniform`: 1000 / 1000 random parameter draws certified.
- `exponential`: 1000 / 1000 random parameter draws certified.
- `logistic`: 1000 / 1000 random parameter draws certified.
- `laplace`: 1000 / 1000 random parameter draws certified.
- `gumbel`: 1000 / 1000 random parameter draws certified.
- `gumbel_min`: 1000 / 1000 random parameter draws certified.
- `cauchy`: 1000 / 1000 random parameter draws certified.
- `half_cauchy`: 1000 / 1000 random parameter draws certified.
- `normal`: 1000 / 1000 random parameter draws certified.
- `lognormal`: 1000 / 1000 random parameter draws certified.
- `half_normal`: 1000 / 1000 random parameter draws certified.
- `rayleigh`: 1000 / 1000 random parameter draws certified.
- `weibull`: 1000 / 1000 random parameter draws certified.
- `frechet`: 1000 / 1000 random parameter draws certified.
- `pareto`: 1000 / 1000 random parameter draws certified.
- `lomax`: 1000 / 1000 random parameter draws certified.
- `log_logistic`: 1000 / 1000 random parameter draws certified.
- `dagum`: 1000 / 1000 random parameter draws certified.
- `burr12`: 1000 / 1000 random parameter draws certified.
- `gompertz`: 1000 / 1000 random parameter draws certified.
- `kumaraswamy`: 1000 / 1000 random parameter draws certified.
- `power_function`: 1000 / 1000 random parameter draws certified.
- `levy`: 1000 / 1000 random parameter draws certified.
- `triangular`: 1000 / 1000 random parameter draws certified.
- `generalized_logistic`: 1000 / 1000 random parameter draws certified.
- `geometric`: 1000 / 1000 random parameter draws certified.
