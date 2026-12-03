# Hot spots: `star-n32-s1`, 1 thread(s), solver `50785c8`

- Solver `50785c8a2d8bc31be837b6b57bb688ecbe6e48d0`; build: Release -O3 -fno-omit-frame-pointer, g++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0, libflint-dev=3.0.1-3.1build1 libgmp-dev=2:6.3.0+dfsg-2ubuntu6.1 libmpfr-dev=4.2.1-1build1.1 , ubuntu24 20261122.23.1, 4 vCPU
- `largest()` time reported by the benchmark under perf: **16.20 s** (area 0.546166, type B1); wall time of the whole process under perf 17.6 s
- perf version 7.0.14, `-F 999 --call-graph fp`; 16K samples of `cpu/cycles/P`, event count (approx.) 60,765,801,604
- Record: `perf record -F 999 --call-graph fp -o <out>/perf.data -- <build>/choi_benchmark <out>/case.txt 1 1`
- Report: `perf report --stdio --no-children --sort dso,symbol` (self) and `perf report --stdio --children --sort dso,symbol -g none` (inclusive), `--percent-limit 0.3`
- Case file SHA-256 `995433781adb17bb9d1aacf940e1aa77094269581ef05ff6a52f99590961ecaf`; binary SHA-256 `b9da0b3abc4b823d3037f4df9f118c478832ab42e883c6d241d9a58d963768de`
- Percentages are perf's overhead: shares of the sampled `cpu/cycles/P` periods, i.e. estimated shares of CPU cycles, not of sample counts. Share × event count estimates the cycles.

## Estimated CPU-cycle share per object

| Share | Object |
| ---: | --- |
| 47.27% | `libgmp.so.10.5.0` |
| 32.77% | `libflint.so.18.0.1` |
| 14.08% | `libc.so.6` |
| 3.25% | `choi_benchmark` |
| 1.53% | `ld-linux-x86-64.so.2` |
| 0.75% | `[kernel.kallsyms]` |
| 0.25% | `libstdc++.so.6.0.33` |
| 0.05% | `libmpfr.so.6.2.1` |
| 0.04% | `libm.so.6` |

## Solver functions by inclusive cycle share (top 30)

Cycles in the function and everything it calls, including GMP/FLINT. Entry points (`main`, `_start`) are omitted; rows below 1% are not listed.

| # | Inclusive | Self | Object | Function |
| ---: | ---: | ---: | --- | --- |
| 1 | 94.65% | 0.00% | `choi_benchmark` | `choi::largest_all()` |
| 2 | 70.87% | 0.00% | `choi_benchmark` | `choi::largest_all()::{lambda()#2}::operator()() const` |
| 3 | 70.87% | 0.00% | `choi_benchmark` | `void choi::parallel_for<...>()` |
| 4 | 42.15% | 0.00% | `choi_benchmark` | `choi::TypeB3::TypeB3()` |
| 5 | 42.10% | 0.00% | `choi_benchmark` | `choi::TypeB3::run_for_v()` |
| 6 | 41.53% | 0.05% | `choi_benchmark` | `choi::TypeB3::run_pair()` |
| 7 | 29.40% | 0.39% | `choi_benchmark` | `choi::RealRoot::real_roots()` |
| 8 | 26.39% | 0.00% | `choi_benchmark` | `choi::FamilyEngine::incremental_shared()` |
| 9 | 14.61% | 0.00% | `choi_benchmark` | `choi::FamilyEngine::Sweep::apply()` |
| 10 | 14.20% | 0.01% | `choi_benchmark` | `choi::TypeF::run()` |
| 11 | 12.66% | 0.04% | `choi_benchmark` | `choi::FamilyEngine::Sweep::insert()` |
| 12 | 11.38% | 0.01% | `choi_benchmark` | `choi::TypeF::evaluate() const` |
| 13 | 11.37% | 0.01% | `choi_benchmark` | `choi::roots_in_quadrant()` |
| 14 | 10.15% | 0.17% | `choi_benchmark` | `choi::operator*()` |
| 15 | 9.87% | 0.05% | `choi_benchmark` | `choi::FieldValue::polynomial()` |
| 16 | 9.80% | 0.01% | `choi_benchmark` | `choi::DoubleStaircase::process_next()` |
| 17 | 9.73% | 0.02% | `choi_benchmark` | `choi::MaintainedStaircase::process_next()` |
| 18 | 9.49% | 0.01% | `choi_benchmark` | `choi::value_at()` |
| 19 | 9.43% | 0.00% | `choi_benchmark` | `choi::EventMap::EventMap()` |
| 20 | 8.97% | 0.00% | `choi_benchmark` | `choi::MaintainedStaircase::schedule()` |
| 21 | 8.35% | 0.01% | `choi_benchmark` | `choi::TypeB3::contact_end()` |
| 22 | 8.03% | 0.01% | `choi_benchmark` | `choi::MaintainedStaircase::build_hinge()` |
| 23 | 7.61% | 0.00% | `choi_benchmark` | `void choi::parallel_for<...>()` |
| 24 | 7.55% | 0.01% | `choi_benchmark` | `choi::EventMap::build_L()::{lambda()#1}::operator()() const` |
| 25 | 7.36% | 0.00% | `choi_benchmark` | `choi::TypeB3::build_chart() const` |
| 26 | 6.96% | 0.01% | `choi_benchmark` | `choi::operator/()` |
| 27 | 5.11% | 0.02% | `choi_benchmark` | `choi::b_detail::sign_before()` |
| 28 | 5.06% | 0.04% | `choi_benchmark` | `choi::operator*()` |
| 29 | 4.76% | 0.00% | `choi_benchmark` | `choi::MaintainedStaircase::replace()` |
| 30 | 4.53% | 0.07% | `choi_benchmark` | `choi::operator+()` |

## Library functions by inclusive cycle share (top 15)

The GMP / FLINT / libc entry points the solver spends its cycles in.

| # | Inclusive | Self | Object | Function |
| ---: | ---: | ---: | --- | --- |
| 1 | 23.86% | 0.03% | `libflint.so.18.0.1` | `qqbar_roots_fmpz_poly` |
| 2 | 20.09% | 2.36% | `libgmp.so.10.5.0` | `__gmpz_gcd` |
| 3 | 10.21% | 1.28% | `libgmp.so.10.5.0` | `__gmpn_gcd` |
| 4 | 10.01% | 0.01% | `libflint.so.18.0.1` | `fmpz_poly_factor_deflation` |
| 5 | 9.81% | 0.26% | `libflint.so.18.0.1` | `fmpz_gcd` |
| 6 | 7.40% | 7.38% | `libgmp.so.10.5.0` | `__gmpn_hgcd2` |
| 7 | 7.31% | 0.64% | `libgmp.so.10.5.0` | `__gmpq_mul` |
| 8 | 7.21% | 0.00% | `libflint.so.18.0.1` | `_fmpz_poly_factor_zassenhaus` |
| 9 | 7.13% | 0.06% | `libflint.so.18.0.1` | `_acb_poly_find_roots` |
| 10 | 6.81% | 0.22% | `libflint.so.18.0.1` | `_acb_poly_refine_roots_durand_kerner` |
| 11 | 5.51% | 3.03% | `libflint.so.18.0.1` | `_arf_add_mpn` |
| 12 | 5.35% | 0.05% | `libflint.so.18.0.1` | `fmpz_gcd3` |
| 13 | 5.33% | 3.70% | `libc.so.6` | `malloc` |
| 14 | 5.03% | 1.86% | `libc.so.6` | `cfree` |
| 15 | 5.01% | 4.98% | `libgmp.so.10.5.0` | `__gmpn_gcd_11` |

## All functions by self cycle share (top 30)

Where the cycles land. Almost all of it is arbitrary-precision arithmetic and allocation called from the solver functions above.

| # | Self | Object | Function |
| ---: | ---: | --- | --- |
| 1 | 7.38% | `libgmp.so.10.5.0` | `__gmpn_hgcd2` |
| 2 | 4.98% | `libgmp.so.10.5.0` | `__gmpn_gcd_11` |
| 3 | 3.70% | `libc.so.6` | `malloc` |
| 4 | 3.03% | `libflint.so.18.0.1` | `_arf_add_mpn` |
| 5 | 2.69% | `libflint.so.18.0.1` | `_arf_set_round_mpn` |
| 6 | 2.36% | `libgmp.so.10.5.0` | `__gmpz_gcd` |
| 7 | 1.93% | `libgmp.so.10.5.0` | `__gmpn_mul_basecase` |
| 8 | 1.90% | `libgmp.so.10.5.0` | `__gmpn_mul_1` |
| 9 | 1.86% | `libc.so.6` | `cfree` |
| 10 | 1.77% | `libgmp.so.10.5.0` | `__gmpn_copyi` |
| 11 | 1.71% | `libflint.so.18.0.1` | `_fmpz_clear_mpz` |
| 12 | 1.65% | `libflint.so.18.0.1` | `n_gcdinv` |
| 13 | 1.53% | `libgmp.so.10.5.0` | `__gmpz_mul` |
| 14 | 1.53% | `ld-linux-x86-64.so.2` | `__tls_get_addr` |
| 15 | 1.37% | `libgmp.so.10.5.0` | `__gmpn_gcd_22` |
| 16 | 1.28% | `libgmp.so.10.5.0` | `__gmpn_gcd` |
| 17 | 1.27% | `libgmp.so.10.5.0` | `__gmpn_divrem_1` |
| 18 | 1.19% | `libgmp.so.10.5.0` | `__gmpn_invert_limb` |
| 19 | 1.18% | `libgmp.so.10.5.0` | `__gmpz_cmp` |
| 20 | 1.14% | `libgmp.so.10.5.0` | `__gmpn_modexact_1_odd` |
| 21 | 0.89% | `libgmp.so.10.5.0` | `__gmpn_gcd_1` |
| 22 | 0.84% | `libgmp.so.10.5.0` | `__gmpn_rshift` |
| 23 | 0.83% | `libflint.so.18.0.1` | `arf_mul_rnd_down` |
| 24 | 0.83% | `libgmp.so.10.5.0` | `__gmpz_add` |
| 25 | 0.82% | `libgmp.so.10.5.0` | `__gmpn_divexact_1` |
| 26 | 0.81% | `libflint.so.18.0.1` | `arf_complex_mul` |
| 27 | 0.80% | `libflint.so.18.0.1` | `_fmpz_new_mpz` |
| 28 | 0.68% | `libgmp.so.10.5.0` | `__gmpz_set` |
| 29 | 0.67% | `libflint.so.18.0.1` | `_arf_set_round_uiui` |
| 30 | 0.64% | `libgmp.so.10.5.0` | `__gmp_default_allocate` |
