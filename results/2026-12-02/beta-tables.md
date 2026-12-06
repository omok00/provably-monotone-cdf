# Certified monotone beta CDF tables

Run 2026-12-02. Each row passed the accuracy certificate of `beta-table-tool` (relative error <= the stated bound for every binary64 x with F(x) >= 2^-1000); monotonicity on all binary64 inputs is structural (`src/beta_table.hpp`). `mpmath max` is the largest relative error observed against mpmath `betainc` at 60 digits on the sampled inputs, and `reversals` counts order reversals among sampled adjacent pairs; both are measurements.

| a | b | median split | pieces (left+right) | size | certified rel. error | mpmath max | adjacent pairs | reversals | ns/call | generate+verify s |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0x1p-1 | 0x1.4p+1 | `0x1.874614865660fp-4` | 781+1,191 | 77.1 KiB | 7.97e-10 | 2.24e-10 | 3,205,441 | 0 | 32.6 | 21.3 |
| 0x1p+1 | 0x1.8p+1 | `0x1.8afc2ae92d495p-2` | 1,532+1,906 | 134.4 KiB | 7.99e-10 | 1.74e-10 | 3,209,822 | 0 | 29.6 | 17.2 |
| 0x1.4p+2 | 0x1.8p+0 | `0x1.9872cd5508c05p-1` | 2,326+1,305 | 141.9 KiB | 7.98e-10 | 1.08e-10 | 3,210,398 | 0 | 27.2 | 27.1 |
| 0x1p+0 | 0x1p+0 | `0x1p-1` | 1+1 | 0.2 KiB | 1.05e-12 | 8.22e-14 | 3,199,596 | 0 | 18.6 | 0.0 |
| 0x1p-1 | 0x1p-1 | `0x1.0000000000001p-1` | 505+500 | 39.4 KiB | 7.98e-10 | 7.13e-10 | 3,202,575 | 0 | 23.3 | 4.4 |
| 0x1.999999999999ap-4 | 0x1.999999999999ap-4 | `0x1.0000000000001p-1` | 404+407 | 31.8 KiB | 7.99e-10 | 7.54e-10 | 3,201,961 | 0 | 28.0 | 3.6 |
| 0x1.9p+5 | 0x1p+0 | `0x1.f8p-1` | 1+1,170 | 45.9 KiB | 7.98e-10 | 4.14e-11 | 3,203,011 | 0 | 19.9 | 1.9 |
| 0x1p+0 | 0x1.9p+5 | `0x1p-6` | 1,084+1 | 42.5 KiB | 7.98e-10 | 1.97e-10 | 3,202,788 | 0 | 16.9 | 1.5 |
| 0x1.9p+7 | 0x1.2cp+8 | `0x1.99769ec67bf7ap-2` | 5,091+5,212 | 402.6 KiB | 8e-10 | 7.06e-10 | 3,230,416 | 0 | 36.6 | 96.2 |
| 0x1p-6 | 0x1p+10 | `0x1p-6` | 10,563+12 | 413.2 KiB | 8e-10 | 5.2e-12 | 3,231,219 | 0 | 14.3 | 40.2 |
| 0x1.d333333333333p+2 | 0x1.47ae147ae147bp-5 | `0x1.f8p-1` | 2,761+1,422 | 163.5 KiB | 7.99e-10 | 5.93e-10 | 3,212,071 | 0 | 26.9 | 185.2 |
