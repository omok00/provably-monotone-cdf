# Certified monotone gamma CDF tables

Run 2026-12-02. Every row passed its own accuracy certificate (relative error <= the stated bound for every binary64 x with F(x) >= 2^-1000, i.e. from `accuracy from`), unless marked otherwise. Monotonicity on all binary64 inputs is structural. `independent max` is the largest relative error observed against MPFR `gamma_inc` at 4096 bits on sampled inputs (a measurement); `reversals` counts order reversals among sampled adjacent pairs (a diagnostic).

| parameters | method | pieces | size | certified rel. error | accuracy from | independent max | adjacent pairs | reversals | ns/call | generate+verify s |
| --- | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| gamma a=0.1 | logquad | 754 | 29.5 KiB | 7.99e-10 | `0x0.0000000000001p-1022` | 7.44e-10 | 4,195,327 | 0 | 27.5 | 0.6 |
| gamma a=0.5 | logquad | 1,231 | 48.1 KiB | 7.99e-10 | `0x0.0000000000001p-1022` | 7.56e-10 | 4,319,394 | 0 | 26.7 | 0.9 |
| gamma a=2 | logquad | 1,757 | 68.7 KiB | 7.98e-10 | `0x1.524a8a563deb3p-535` | 7.76e-10 | 4,456,125 | 0 | 27.6 | 1.3 |
| gamma a=3.7 | logquad | 2,321 | 90.7 KiB | 8e-10 | `0x1.7ab998deb677p-535` | 7.85e-10 | 4,602,771 | 0 | 25.8 | 2.1 |
| gamma a=50 | logquad | 5,027 | 196.4 KiB | 8e-10 | `0x1.000d38f122531p-16` | 7.8e-10 | 5,306,279 | 0 | 23.7 | 6.0 |
| chi2 df=1 | logquad | 1,232 | 48.2 KiB | 7.97e-10 | `0x0.0000000000001p-1022` | 7.51e-10 | 4,319,607 | 0 | 24.8 | 0.9 |
| chi2 df=3 | logquad | 1,675 | 65.5 KiB | 7.97e-10 | `0x0.0000000000001p-1022` | 7.62e-10 | 4,434,803 | 0 | 31.8 | 1.1 |
| chi2 df=10 | logquad | 2,508 | 98.0 KiB | 7.99e-10 | `0x1.16429874a4bb3p-264` | 7.53e-10 | 4,651,370 | 0 | 32.6 | 1.7 |
| exponential (a=1) | logquad | 1,541 | 60.2 KiB | 7.98e-10 | `0x0.0000000000001p-1022` | 7.27e-10 | 4,399,983 | 0 | 29.7 | 0.9 |
| gamma a=2^-10 | logquad | 176 | 6.9 KiB | 7.82e-10 | `0x0.0000000000001p-1022` | 6.09e-10 | 4,045,028 | 0 | 24.4 | 0.1 |
| gamma a=4096 | logquad | 6,974 | 272.5 KiB | 8e-10 | `0x1.0c7d5f164c58bp+11` | 2.42e-10 | 5,812,469 | 0 | 26.4 | 145.2 |
| gamma a=2.5 s=3 | logquad | 2,005 | 78.4 KiB | 7.99e-10 | `0x1.3c71423c22cf4p-534` | 7.54e-10 | 4,520,590 | 0 | 28.8 | 1.3 |
| gamma a=0.3 s=1000 | logquad | 988 | 38.6 KiB | 7.96e-10 | `0x0.0000000000001p-1022` | 7.29e-10 | 4,256,178 | 0 | 28.1 | 0.6 |
| gamma a=7.25 s=0.01 | logquad | 2,708 | 105.8 KiB | 7.97e-10 | `0x1.67ab428e98691p-270` | 7.65e-10 | 4,703,364 | 0 | 28.1 | 2.0 |
| gamma a=0.5 | loglog | 45,578 | 1.04 MiB | 8e-10 | `0x0.0000000000001p-1022` | 3.97e-10 | 4,181,390 | 0 | 41.7 | 17.3 |
| gamma a=2 | loglog | 86,518 | 1.98 MiB | 8e-10 | `0x1.524a8a563deb3p-535` | 3.95e-10 | 4,345,121 | 0 | 31.8 | 33.7 |
| gamma a=50 | loglog | 394,371 | 9.03 MiB | 8e-10 | `0x1.0f1d7874cf0f1p-16` | 3.99e-10 | 5,576,487 | 0 | 73.4 | 229.2 |
| gamma a=0.5 | linear | 204,116 | 3.11 MiB | 8e-10 | `0x0.0000000000001p-1022` | 7.97e-10 | 4,611,425 | 0 | 13.3 | 23.4 |
| gamma a=2 | linear | 551,869 | 8.42 MiB | 8e-10 | `0x1.6a09e667f3bcdp-500` | 7.88e-10 | 5,654,655 | 0 | 26.8 | 35.7 |
| gamma a=50 | linear | 12,361,061 | 188.61 MiB | 8e-10 | `0x1.37bb703a36b7cp-16` | 7.95e-10 | 41,082,185 | 0 | 49.0 | 820.4 |
