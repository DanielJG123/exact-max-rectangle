# Hot spots: `g2-convex-n128-s0`, 1 thread(s), solver `50785c8`

- Solver `50785c8a2d8bc31be837b6b57bb688ecbe6e48d0`; build: Release -O3 -fno-omit-frame-pointer, g++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0, libflint-dev=3.0.1-3.1build1 libgmp-dev=2:6.3.0+dfsg-2ubuntu6.1 libmpfr-dev=4.2.1-1build1.1 , ubuntu24 20261122.23.1, 4 vCPU
- `largest()` time reported by the benchmark under perf: **61.95 s** (area 1.999913, type F); wall time of the whole process under perf 63.7 s
- perf version 7.0.14, `-F 999 --call-graph fp`; 62K samples of `cpu/cycles/P`, event count (approx.) 231,837,706,763
- Record: `perf record -F 999 --call-graph fp -o <out>/perf.data -- <build>/choi_benchmark <out>/case.txt 1 1`
- Report: `perf report --stdio --no-children --sort dso,symbol` (self) and `perf report --stdio --children --sort dso,symbol -g none` (inclusive), `--percent-limit 0.3`
- Case file SHA-256 `60d37dc025558e5ceae61664e474e0ff53f7f2079a8e8b7408285e8d3f520e98`; binary SHA-256 `b9da0b3abc4b823d3037f4df9f118c478832ab42e883c6d241d9a58d963768de`
- Percentages are perf's overhead: shares of the sampled `cpu/cycles/P` periods, i.e. estimated shares of CPU cycles, not of sample counts. Share × event count estimates the cycles.

## Estimated CPU-cycle share per object

| Share | Object |
| ---: | --- |
| 40.90% | `libgmp.so.10.5.0` |
| 36.06% | `libflint.so.18.0.1` |
| 17.75% | `libc.so.6` |
| 3.60% | `choi_benchmark` |
| 0.63% | `ld-linux-x86-64.so.2` |
| 0.56% | `[kernel.kallsyms]` |
| 0.37% | `libstdc++.so.6.0.33` |
| 0.12% | `libmpfr.so.6.2.1` |
| 0.01% | `libm.so.6` |
| 0.00% | `[ena]` |

## Solver functions by inclusive cycle share (top 30)

Cycles in the function and everything it calls, including GMP/FLINT. Entry points (`main`, `_start`) are omitted; rows below 1% are not listed.

| # | Inclusive | Self | Object | Function |
| ---: | ---: | ---: | --- | --- |
| 1 | 93.55% | 0.00% | `choi_benchmark` | `choi::largest_all()` |
| 2 | 93.20% | 0.03% | `choi_benchmark` | `choi::TypeF::run()` |
| 3 | 63.21% | 0.00% | `choi_benchmark` | `choi::TypeF::generate()` |
| 4 | 62.59% | 0.00% | `choi_benchmark` | `void choi::parallel_for<...>()` |
| 5 | 62.58% | 0.03% | `choi_benchmark` | `choi::TypeF::generate()::{lambda()#1}::operator()() const` |
| 6 | 60.08% | 0.07% | `choi_benchmark` | `choi::TypeF::generate()::{lambda()#3}::operator()() const::{lambda()#1}::operator()() const` |
| 7 | 42.46% | 0.05% | `choi_benchmark` | `choi::TypeF::fast_nonneg_roots()` |
| 8 | 41.19% | 1.20% | `choi_benchmark` | `choi::RealRoot::real_roots()` |
| 9 | 28.14% | 0.02% | `choi_benchmark` | `choi::TypeF::evaluate() const` |
| 10 | 16.29% | 0.00% | `choi_benchmark` | `choi::value_at()` |
| 11 | 13.29% | 0.00% | `choi_benchmark` | `choi::operator/()` |
| 12 | 5.35% | 0.03% | `choi_benchmark` | `choi::operator-()` |
| 13 | 5.34% | 0.10% | `choi_benchmark` | `choi::operator*()` |
| 14 | 5.30% | 0.01% | `choi_benchmark` | `choi::FieldValue::polynomial()` |
| 15 | 4.73% | 0.10% | `choi_benchmark` | `choi::operator+()` |
| 16 | 4.18% | 0.00% | `choi_benchmark` | `choi::TypeF::feasible_by_rays() const` |
| 17 | 4.00% | 0.00% | `choi_benchmark` | `choi::TypeF::evaluate() const::{lambda()#1}::operator()() const` |
| 18 | 3.80% | 0.00% | `choi_benchmark` | `choi::roots_in_quadrant()` |
| 19 | 3.10% | 0.05% | `choi_benchmark` | `choi::local_lin()` |
| 20 | 2.31% | 0.00% | `choi_benchmark` | `choi::operator*()` |
| 21 | 1.98% | 0.01% | `choi_benchmark` | `void std::vector<...>::_M_realloc_insert<...>()` |
| 22 | 1.90% | 0.00% | `choi_benchmark` | `choi::TypeF::bc_polys() const` |
| 23 | 1.80% | 0.15% | `choi_benchmark` | `std::vector<...>::~vector()` |
| 24 | 1.78% | 0.00% | `choi_benchmark` | `choi::TypeF::bc_polys() const::{lambda()#1}::operator()() const` |
| 25 | 1.75% | 0.10% | `choi_benchmark` | `choi::RealRoot::real_roots()::{lambda()#1}::operator()() const` |
| 26 | 1.72% | 0.09% | `choi_benchmark` | `std::vector<...>::vector()` |
| 27 | 1.49% | 0.00% | `choi_benchmark` | `choi::fdetail::qreduce()` |
| 28 | 1.44% | 0.00% | `choi_benchmark` | `choi::TypeF::evaluate() const::{lambda()#1}::operator()() const` |
| 29 | 1.36% | 0.13% | `choi_benchmark` | `std::_Rb_tree<...>::_M_erase()` |
| 30 | 1.19% | 0.03% | `choi_benchmark` | `choi::TypeF::rect() const` |

## Library functions by inclusive cycle share (top 15)

The GMP / FLINT / libc entry points the solver spends its cycles in.

| # | Inclusive | Self | Object | Function |
| ---: | ---: | ---: | --- | --- |
| 1 | 28.20% | 0.03% | `libflint.so.18.0.1` | `qqbar_roots_fmpz_poly` |
| 2 | 14.48% | 0.17% | `libflint.so.18.0.1` | `_acb_poly_find_roots` |
| 3 | 14.01% | 1.54% | `libgmp.so.10.5.0` | `__gmpz_gcd` |
| 4 | 13.53% | 0.45% | `libflint.so.18.0.1` | `_acb_poly_refine_roots_durand_kerner` |
| 5 | 11.23% | 0.00% | `libflint.so.18.0.1` | `fmpq_poly_xgcd` |
| 6 | 11.22% | 0.00% | `libflint.so.18.0.1` | `_fmpq_poly_xgcd` |
| 7 | 9.84% | 0.96% | `libgmp.so.10.5.0` | `__gmpn_gcd` |
| 8 | 8.37% | 2.99% | `libc.so.6` | `malloc` |
| 9 | 7.51% | 0.05% | `libflint.so.18.0.1` | `_fmpz_poly_xgcd_modular` |
| 10 | 7.09% | 3.69% | `libflint.so.18.0.1` | `_arf_add_mpn` |
| 11 | 6.79% | 6.76% | `libgmp.so.10.5.0` | `__gmpn_hgcd2` |
| 12 | 6.25% | 0.08% | `libflint.so.18.0.1` | `_acb_poly_validate_roots` |
| 13 | 6.24% | 0.04% | `libflint.so.18.0.1` | `fmpz_gcd3` |
| 14 | 5.59% | 0.02% | `libflint.so.18.0.1` | `_fmpz_vec_content_chained` |
| 15 | 5.44% | 0.13% | `libflint.so.18.0.1` | `fmpz_gcd` |

## All functions by self cycle share (top 30)

Where the cycles land. Almost all of it is arbitrary-precision arithmetic and allocation called from the solver functions above.

| # | Self | Object | Function |
| ---: | ---: | --- | --- |
| 1 | 6.76% | `libgmp.so.10.5.0` | `__gmpn_hgcd2` |
| 2 | 4.17% | `libflint.so.18.0.1` | `_arf_set_round_mpn` |
| 3 | 3.69% | `libflint.so.18.0.1` | `_arf_add_mpn` |
| 4 | 3.56% | `libgmp.so.10.5.0` | `__gmpz_cmp` |
| 5 | 3.31% | `libflint.so.18.0.1` | `n_gcdinv` |
| 6 | 2.99% | `libc.so.6` | `malloc` |
| 7 | 2.34% | `libgmp.so.10.5.0` | `__gmpn_mul_basecase` |
| 8 | 2.21% | `libflint.so.18.0.1` | `_fmpz_clear_mpz` |
| 9 | 2.00% | `libgmp.so.10.5.0` | `__gmpn_copyi` |
| 10 | 1.86% | `libc.so.6` | `cfree` |
| 11 | 1.78% | `libgmp.so.10.5.0` | `__gmpn_mul_1` |
| 12 | 1.63% | `libgmp.so.10.5.0` | `__gmpn_mod_1_1p` |
| 13 | 1.60% | `libflint.so.18.0.1` | `arf_mul_rnd_down` |
| 14 | 1.54% | `libgmp.so.10.5.0` | `__gmpz_gcd` |
| 15 | 1.20% | `choi_benchmark` | `choi::RealRoot::real_roots()` |
| 16 | 1.18% | `libgmp.so.10.5.0` | `__gmpn_invert_limb` |
| 17 | 1.16% | `libgmp.so.10.5.0` | `__gmpz_mul` |
| 18 | 1.13% | `libflint.so.18.0.1` | `arf_complex_mul` |
| 19 | 1.05% | `libgmp.so.10.5.0` | `__gmpn_divrem_1` |
| 20 | 1.05% | `libgmp.so.10.5.0` | `__gmpn_gcd_11` |
| 21 | 0.98% | `libc.so.6` | `0x00000000000a9bc3` |
| 22 | 0.96% | `libgmp.so.10.5.0` | `__gmpn_gcd` |
| 23 | 0.96% | `libc.so.6` | `0x00000000000a9ba9` |
| 24 | 0.89% | `libgmp.so.10.5.0` | `__gmpz_set` |
| 25 | 0.89% | `libflint.so.18.0.1` | `_arf_set_round_uiui` |
| 26 | 0.80% | `libgmp.so.10.5.0` | `__gmpn_divexact_1` |
| 27 | 0.75% | `libgmp.so.10.5.0` | `__gmpn_submul_1` |
| 28 | 0.73% | `libflint.so.18.0.1` | `arf_sub` |
| 29 | 0.71% | `libgmp.so.10.5.0` | `__gmpn_modexact_1_odd` |
| 30 | 0.67% | `libgmp.so.10.5.0` | `__gmpn_gcd_22` |
