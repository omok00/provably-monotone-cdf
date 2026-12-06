# SciPy CDF adjacent-input monotonicity scan

This is a diagnostic for this pinned environment and sample, not a statement about all inputs, versions or platforms. Zero observed violations is not a proof of monotonicity.

- Environment: Windows-11-10.0.26300-SP0 (AMD64), CPython 3.12.14, SciPy 1.18.1, NumPy 2.4.2; binary64 inputs and outputs.
- Run: 2026-12-02, base seed 20261202, 12 worker processes, total wall time 25.9 s.
- Continuous cases test the pair x, nextafter(x, +inf); discrete cases test consecutive integers k, k + 1. A violation is CDF(second) < CDF(first) with both outputs finite; the decrease is measured in units of `np.spacing(CDF(first))`.
- Command: `uv run --no-project --python 3.12 --with scipy==1.18.1 --with numpy==2.4.2 python scripts/scan_scipy_monotonicity.py`
- Full data, including the five largest decreases per case and their scalar re-checks: [scipy-scan.json](scipy-scan.json).

| distribution | parameters | pairs tested | violations | violation rate | largest decrease (ULP) | one example x (hex) |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| norm | - | 2,000,000 | 7,554 | 3.777e-03 | 8 | `-0x1.67e458103b9b3p+0` |
| expon | - | 2,000,000 | 4,296 | 2.148e-03 | 3 | `0x1.efdedc447c98ap-3` |
| logistic | - | 2,000,000 | 0 | 0 | - | - |
| cauchy | - | 2,000,000 | 0 | 0 | - | - |
| laplace | - | 2,000,000 | 0 | 0 | - | - |
| gumbel_r | - | 2,000,000 | 0 | 0 | - | - |
| gumbel_l | - | 2,000,000 | 2,939 | 1.470e-03 | 3 | `-0x1.63f4f2d157c55p-1` |
| weibull_min | c=0.5 | 2,000,000 | 2,455 | 1.228e-03 | 2 | `0x1.2c4da0d912b23p-7` |
| weibull_min | c=1.5 | 2,000,000 | 1,049 | 5.245e-04 | 2 | `0x1.0207018c38a68p-2` |
| weibull_min | c=3 | 2,000,000 | 11 | 5.500e-06 | 1 | `0x1.db4330711ca13p-2` |
| rayleigh | - | 2,000,000 | 950 | 4.750e-04 | 2 | `0x1.638f7443e6cedp-1` |
| lognorm | s=0.5 | 2,000,000 | 3,533 | 1.767e-03 | 8 | `0x1.fa00b3ab0f240p-2` |
| lognorm | s=1 | 2,000,000 | 5,926 | 2.963e-03 | 8 | `0x1.f287c6dee76edp-3` |
| halfnorm | - | 2,000,000 | 10,746 | 5.373e-03 | 3 | `0x1.5492cc1ce177ep+0` |
| pareto | b=2.5 | 2,000,000 | 0 | 0 | - | - |
| lomax | c=2.5 | 2,000,000 | 2,845 | 1.422e-03 | 2 | `0x1.dc0a2b7bfcf80p-6` |
| fisk | c=3 | 2,000,000 | 0 | 0 | - | - |
| gompertz | c=1 | 2,000,000 | 4,069 | 2.034e-03 | 4 | `0x1.fe946a9abd2aep-2` |
| arcsine | - | 2,000,000 | 0 | 0 | - | - |
| powerlaw | a=2.5 | 2,000,000 | 0 | 0 | - | - |
| levy | - | 2,000,000 | 8,484 | 4.242e-03 | 8 | `0x1.008e25d73476bp-1` |
| uniform | - | 2,000,000 | 0 | 0 | - | - |
| triang | c=0.3 | 2,000,000 | 0 | 0 | - | - |
| genlogistic | c=2.5 | 2,000,000 | 0 | 0 | - | - |
| burr12 | c=2, d=3 | 2,000,000 | 1,139 | 5.695e-04 | 3 | `0x1.b2e5c9e5d0076p-2` |
| t | df=1 | 2,000,000 | 16 | 8.000e-06 | 3 | `-0x1.cd82536d65c34p-2` |
| t | df=2 | 2,000,000 | 1,169 | 5.845e-04 | 2 | `-0x1.b1d68cce185c4p+0` |
| t | df=3 | 2,000,000 | 23,530 | 1.176e-02 | 4 | `-0x1.1b8bee07fd824p+0` |
| t | df=10 | 2,000,000 | 22,154 | 1.108e-02 | 7 | `-0x1.f20e3db6221a1p+0` |
| gamma | a=0.1 | 2,000,000 | 12,041 | 6.020e-03 | 7 | `0x1.5aa862ec12963p-2` |
| gamma | a=0.5 | 2,000,000 | 42,095 | 2.105e-02 | 24 | `0x1.1a53edb186fa8p+0` |
| gamma | a=2 | 2,000,000 | 13,421 | 6.711e-03 | 15 | `0x1.60cb461415200p-7` |
| gamma | a=3.7 | 2,000,000 | 51,435 | 2.572e-02 | 19 | `0x1.daec76460b763p+1` |
| gamma | a=50 | 2,000,000 | 10,005 | 5.003e-03 | 431 | `0x1.608d10925b200p-4` |
| beta | a=0.5, b=2.5 | 2,000,000 | 23,721 | 1.186e-02 | 3 | `0x1.9a53d2a6159e6p-4` |
| beta | a=2, b=3 | 2,000,000 | 28,949 | 1.447e-02 | 4 | `0x1.b14e80ca09be4p-4` |
| beta | a=5, b=1.5 | 2,000,000 | 24,100 | 1.205e-02 | 4 | `0x1.fa3f188a61c85p-2` |
| chi2 | df=1 | 2,000,000 | 42,212 | 2.111e-02 | 24 | `0x1.38e0e09863042p+1` |
| chi2 | df=3 | 2,000,000 | 57,780 | 2.889e-02 | 51 | `0x1.979a46e6f67f9p+1` |
| chi2 | df=10 | 2,000,000 | 57,671 | 2.884e-02 | 29 | `0x1.7a625987a9800p-7` |
| maxwell | - | 2,000,000 | 51,947 | 2.597e-02 | 49 | `0x1.c7e3cb65226f9p+0` |
| invgauss | mu=1 | 2,000,000 | 46,344 | 2.317e-02 | 1990 | `0x1.e38d899991400p-11` |
| f | dfn=5, dfd=7 | 2,000,000 | 28,094 | 1.405e-02 | 9 | `0x1.c3852fda728bap-3` |
| poisson | mu=4 | 10,531 | 0 | 0 | - | - |
| poisson | mu=30.5 | 11,078 | 0 | 0 | - | - |
| binom | n=50, p=0.3 | 9,609 | 0 | 0 | - | - |
| geom | p=0.2 | 18,291 | 0 | 0 | - | - |
| nbinom | n=5, p=0.4 | 14,192 | 0 | 0 | - | - |

- Cases with at least one violation: 32 of 48.
- Recorded counterexamples reproduced by scalar calls: 160 of 160.
- The example x is the pair with the largest decrease (ties: the smallest x).
- Skipped distributions: none.
- Reduced sample sizes: none (every continuous case requests 2,000,000 distinct inputs).
- Pairs with a non-finite CDF output (included in pairs tested, never counted as violations): invgauss(mu=1) 7,942 (x from `0x0.0000000000001p-1022` to `0x0.1ff764cd2f65bp-1022`).
