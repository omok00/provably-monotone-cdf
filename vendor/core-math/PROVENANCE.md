# CORE-MATH erfc

Unmodified binary64 `erfc.c` from the CORE-MATH mirror:

- Repository: https://github.com/Cactus-proj/core-math
- Commit: `91d2102cefc484aacfccc9acd737c4f4410813af`
- Source: `src/binary64/erfc/erfc.c`
- SHA-256: `53b96001983317d267b3d9867995a74fe21fffe44931d53cc51d0fd688fe9964`
- License: MIT, included in `LICENSE` and in the source header.
- Upstream project: https://core-math.gitlabpages.inria.fr/

The normal-CDF composition relies on upstream's correctly-rounded erfc contract.
Local comparisons with MPFR are diagnostics, not an exhaustive proof of erfc.c.

The checked Windows/MinGW build uses `-O2 -msse4.1 -mavx -mfma
-fno-fast-math -ffp-contract=off`. Explicit upstream FMA calls remain fused;
ordinary CDF interpolation operations are not contracted. This build needs an
AVX/FMA-capable CPU (checked before the normal composition is called). The FP
environment must remain round-to-nearest, ties-to-even, with gradual underflow.

# CORE-MATH binary64 kernels added 2026-12-02

Used by the compositional monotone CDFs (`monocdf/`, `src/compositional/`).

- Repository: https://gitlab.inria.fr/core-math/core-math
- Commit: `4531625f19bbc37c122cb3a6d3084c00db98a70a` (2026-11-30)
- Sources: `src/binary64/<f>/` for `exp`, `expm1`, `log`, `log1p`, `erf`,
  `atanpi`, `asinpi`, `pow`, stored under `binary64/<f>/` with their own
  `dint.h`/`pow.h`/`qint.h`.
- License: MIT (the same `LICENSE` file).

Upstream SHA-256 of the files as downloaded:

```
b048e44149bb89775903171ff45c199f00f0ab6fda1795473f5a1bb64a1d89be  asinpi/asinpi.c
6926fbbcbfcef3c36a8410fe3d16d127898f580f22efbfe19471dbb78d635c28  atanpi/atanpi.c
a984176d6b175699c0da69827776f6dab98fad9cf17fd8c8af53558f2c85b39f  erf/erf.c
6a1ff15029530a30bd2ba2b650be618fb025a2bf725f3d6907f5866751ca7391  exp/exp.c
f33b7d36cdfe319d52d57cb048d8f72ccaf1e9b7038dd74672e0c8ee6a99c033  expm1/expm1.c
73f778e1ca7656fa473fc48e934ac5d359d4fd7d3c2d8ebcaa2edd5ff09b3eb5  log/log.c
c6ecf6c039cc76461cf4d2325e8336e3070db2cf8667bdf4f988be0a7eb3eb27  log1p/log1p.c
dc504fcae068dfd0a85eaa2f5d2cfc9cadbc3a4e87fff0c5b78b44f2988b9122  pow/pow.c
9eb5878abe785c3ef4c232255ed6d9d71a80ea70252f983a38756f10abc7e515  log/dint.h
aadebd47cc82571731a4ae5e85501caf6b30b3ef4820f6f659d7033cacf157bb  log1p/dint.h
c62a9788d872c314c743a821602d6819e5c13113b70f6d4a5d0076695dc413ef  pow/dint.h
25780c20481d5e4f2a61ee9794eff18f3eeae403d6148e387e7270c2b70317c0  pow/pow.h
32de9c10388056e2294339e3302c3695cdf4abc87ca790ad48917d9794bfb6e4  pow/qint.h
```

## One local patch

`log1p/log1p.c` is the only modified file (patched SHA-256
`3dee7393550da3f8e43a361f108101ba342b87d895c27bfe5dd789d9da2efb24`).
Upstream line 484 tests a 52-bit significand with the mask `~0ul>>12`. On LLP64
targets (Windows/MinGW) `unsigned long` is 32 bits, so the mask covers only the
low 20 bits; every sibling file writes `~0ull`. The patch changes `ul` to
`ull`. The line belongs to the accurate path's adjustment of the middle limb.
No input was found on which the unpatched Windows build returns a wrong result;
the patch is defensive and makes the code do what it does on LP64 targets.

## Build and diagnostic

Compiled with `gcc -std=gnu11 -O2 -msse4.1 -mavx -mfma -fno-fast-math
-ffp-contract=off` (`exp.c` and `expm1.c` use the GNU `asm` keyword, so
`-std=c11` does not compile them). `build/monocdf/kernel-check.exe` compares all
nine kernels (these eight and `erfc`) with MPFR's 53-bit round-to-nearest
results on the upstream worst-case files and on random inputs:
`results/2026-12-02/kernel-check.jsonl` records 5,189,376 worst-case inputs and
8,998,034 random inputs with no mismatch. That is a diagnostic of this build,
not a proof of the kernels' correct-rounding contract. The worst-case files
(about 75 MB) are fetched to `build/core-math-wc/` and are not vendored.
