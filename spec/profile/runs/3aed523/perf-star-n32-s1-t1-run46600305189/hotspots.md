# Hot spots: `star-n32-s1`, 1 thread(s), solver `3aed523`

- Solver `3aed5238628063a8dfb73d2dc490761b0ec39c7a`; build: Release -O3 -fno-omit-frame-pointer, g++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0, libflint-dev=3.0.1-3.1build1 libgmp-dev=2:6.3.0+dfsg-2ubuntu6.1 libmpfr-dev=4.2.1-1build1.1 , ubuntu24 20261122.23.1, 4 vCPU
- `largest()` time reported by the benchmark under perf: **53.45 s** (area 0.546166, type B1); wall time of the whole process under perf 55.3 s
- perf version 7.0.14, `-F 999 --call-graph fp`; 53K samples of `cpu/cycles/P`, event count (approx.) 201,174,935,065
- Record: `perf record -F 999 --call-graph fp -o <out>/perf.data -- <build>/choi_benchmark <out>/case.txt 1 1`
- Report: `perf report --stdio --no-children --sort dso,symbol` (self) and `perf report --stdio --children --sort dso,symbol -g none` (inclusive), `--percent-limit 0.3`
- Case file SHA-256 `995433781adb17bb9d1aacf940e1aa77094269581ef05ff6a52f99590961ecaf`; binary SHA-256 `4f45437e4ff30ae712ab51b5564788ddd24b8e54feef5285b74c18a8ad3d1e47`
- Percentages are perf's overhead: shares of the sampled `cpu/cycles/P` periods, i.e. estimated shares of CPU cycles, not of sample counts. Share × event count estimates the cycles.

## Estimated CPU-cycle share per object

| Share | Object |
| ---: | --- |
| 51.31% | `libgmp.so.10.5.0` |
| 22.05% | `libc.so.6` |
| 20.05% | `libflint.so.18.0.1` |
| 4.48% | `choi_benchmark` |
| 1.26% | `ld-linux-x86-64.so.2` |
| 0.45% | `[kernel.kallsyms]` |
| 0.34% | `libstdc++.so.6.0.33` |
| 0.05% | `libmpfr.so.6.2.1` |
| 0.01% | `libm.so.6` |
| 0.00% | `[ena]` |

## Solver functions by inclusive cycle share (top 30)

Cycles in the function and everything it calls, including GMP/FLINT. Entry points (`main`, `_start`) are omitted; rows below 1% are not listed.

| # | Inclusive | Self | Object | Function |
| ---: | ---: | ---: | --- | --- |
| 1 | 95.72% | 0.00% | `choi_benchmark` | `choi::largest_all()` |
| 2 | 80.22% | 0.00% | `choi_benchmark` | `choi::largest_all()::{lambda()#1}::operator()() const` |
| 3 | 80.22% | 0.00% | `choi_benchmark` | `void choi::parallel_for<...>()` |
| 4 | 71.51% | 0.00% | `choi_benchmark` | `choi::TypeB3::TypeB3()` |
| 5 | 71.34% | 0.04% | `choi_benchmark` | `choi::TypeB3::run_pair()` |
| 6 | 45.43% | 0.02% | `choi_benchmark` | `choi::TypeB3::contact_end()` |
| 7 | 39.92% | 0.01% | `choi_benchmark` | `choi::TypeB3::midpoint() const` |
| 8 | 25.74% | 0.55% | `choi_benchmark` | `choi::operator*()` |
| 9 | 24.48% | 0.03% | `choi_benchmark` | `choi::TypeB3::sides() const` |
| 10 | 15.99% | 0.25% | `choi_benchmark` | `choi::RealRoot::real_roots()` |
| 11 | 10.52% | 0.10% | `choi_benchmark` | `choi::reduced()` |
| 12 | 10.34% | 0.00% | `choi_benchmark` | `choi::EventMap::EventMap()` |
| 13 | 9.24% | 0.16% | `choi_benchmark` | `choi::operator+()` |
| 14 | 8.61% | 0.00% | `choi_benchmark` | `void choi::parallel_for<...>()` |
| 15 | 8.56% | 0.02% | `choi_benchmark` | `choi::EventMap::build_L()::{lambda()#1}::operator()() const` |
| 16 | 8.01% | 0.01% | `choi_benchmark` | `choi::FamilyEngine::incremental_shared()` |
| 17 | 7.01% | 0.05% | `choi_benchmark` | `choi::b_detail::sign_before()` |
| 18 | 6.62% | 0.00% | `choi_benchmark` | `choi::TypeB3::check()` |
| 19 | 6.53% | 0.06% | `choi_benchmark` | `choi::operator-()` |
| 20 | 6.22% | 0.01% | `choi_benchmark` | `choi::roots_in_quadrant()` |
| 21 | 5.78% | 0.01% | `choi_benchmark` | `choi::b_detail::frac_sub()` |
| 22 | 5.77% | 0.03% | `choi_benchmark` | `choi::FieldValue::polynomial()` |
| 23 | 5.38% | 0.01% | `choi_benchmark` | `choi::b_detail::x_on_edge_at()` |
| 24 | 5.24% | 0.31% | `choi_benchmark` | `std::vector<...>::vector()` |
| 25 | 5.12% | 0.00% | `choi_benchmark` | `choi::TypeF::run()` |
| 26 | 4.74% | 0.02% | `choi_benchmark` | `choi::Charts::y_on() const` |
| 27 | 4.68% | 0.01% | `choi_benchmark` | `choi::Charts::mid()` |
| 28 | 4.43% | 0.40% | `choi_benchmark` | `std::vector<...>::~vector()` |
| 29 | 4.43% | 0.00% | `choi_benchmark` | `choi::FamilyEngine::Sweep::apply()` |
| 30 | 4.15% | 0.00% | `choi_benchmark` | `choi::TypeF::evaluate() const` |

## Library functions by inclusive cycle share (top 15)

The GMP / FLINT / libc entry points the solver spends its cycles in.

| # | Inclusive | Self | Object | Function |
| ---: | ---: | ---: | --- | --- |
| 1 | 18.61% | 3.24% | `libgmp.so.10.5.0` | `__gmpz_gcd` |
| 2 | 11.29% | 1.11% | `libgmp.so.10.5.0` | `__gmpq_mul` |
| 3 | 11.13% | 0.01% | `libflint.so.18.0.1` | `qqbar_roots_fmpz_poly` |
| 4 | 9.45% | 6.78% | `libc.so.6` | `malloc` |
| 5 | 9.09% | 1.27% | `libgmp.so.10.5.0` | `__gmp_default_allocate` |
| 6 | 8.05% | 3.09% | `libc.so.6` | `cfree` |
| 7 | 7.57% | 0.29% | `libflint.so.18.0.1` | `fmpz_gcd` |
| 8 | 7.46% | 1.54% | `libgmp.so.10.5.0` | `__gmpz_init_set` |
| 9 | 6.73% | 1.52% | `libgmp.so.10.5.0` | `__gmpn_gcd` |
| 10 | 6.11% | 3.06% | `libgmp.so.10.5.0` | `__gmpz_mul` |
| 11 | 5.19% | 0.99% | `libgmp.so.10.5.0` | `__gmpz_realloc` |
| 12 | 5.05% | 5.03% | `libgmp.so.10.5.0` | `__gmpn_gcd_11` |
| 13 | 4.52% | 0.01% | `libflint.so.18.0.1` | `fmpq_poly_gcd` |
| 14 | 4.46% | 0.04% | `libflint.so.18.0.1` | `_fmpq_poly_gcd` |
| 15 | 4.23% | 4.21% | `libgmp.so.10.5.0` | `__gmpn_hgcd2` |

## All functions by self cycle share (top 30)

Where the cycles land. Almost all of it is arbitrary-precision arithmetic and allocation called from the solver functions above.

| # | Self | Object | Function |
| ---: | ---: | --- | --- |
| 1 | 6.78% | `libc.so.6` | `malloc` |
| 2 | 5.03% | `libgmp.so.10.5.0` | `__gmpn_gcd_11` |
| 3 | 4.21% | `libgmp.so.10.5.0` | `__gmpn_hgcd2` |
| 4 | 3.24% | `libgmp.so.10.5.0` | `__gmpz_gcd` |
| 5 | 3.09% | `libc.so.6` | `cfree` |
| 6 | 3.06% | `libgmp.so.10.5.0` | `__gmpz_mul` |
| 7 | 2.40% | `libgmp.so.10.5.0` | `__gmpn_copyi` |
| 8 | 2.22% | `libgmp.so.10.5.0` | `__gmpn_modexact_1_odd` |
| 9 | 2.11% | `libgmp.so.10.5.0` | `__gmpn_mul_1` |
| 10 | 1.67% | `libflint.so.18.0.1` | `_fmpz_clear_mpz` |
| 11 | 1.54% | `libgmp.so.10.5.0` | `__gmpz_init_set` |
| 12 | 1.54% | `libflint.so.18.0.1` | `_arf_add_mpn` |
| 13 | 1.54% | `libgmp.so.10.5.0` | `__gmpn_divrem_1` |
| 14 | 1.52% | `libgmp.so.10.5.0` | `__gmpn_gcd` |
| 15 | 1.45% | `libflint.so.18.0.1` | `_arf_set_round_mpn` |
| 16 | 1.40% | `libgmp.so.10.5.0` | `__gmpz_add` |
| 17 | 1.36% | `libgmp.so.10.5.0` | `__gmpn_gcd_1` |
| 18 | 1.27% | `libgmp.so.10.5.0` | `__gmpn_divexact_1` |
| 19 | 1.27% | `libgmp.so.10.5.0` | `__gmp_default_allocate` |
| 20 | 1.26% | `ld-linux-x86-64.so.2` | `__tls_get_addr` |
| 21 | 1.15% | `libgmp.so.10.5.0` | `__gmpn_invert_limb` |
| 22 | 1.11% | `libgmp.so.10.5.0` | `__gmpq_mul` |
| 23 | 1.06% | `libgmp.so.10.5.0` | `__gmpn_mul_basecase` |
| 24 | 1.01% | `libgmp.so.10.5.0` | `__gmpn_gcd_22` |
| 25 | 0.99% | `libgmp.so.10.5.0` | `__gmpz_realloc` |
| 26 | 0.98% | `libgmp.so.10.5.0` | `__gmpz_divexact_gcd` |
| 27 | 0.93% | `libgmp.so.10.5.0` | `__gmpz_set` |
| 28 | 0.90% | `libgmp.so.10.5.0` | `__gmpn_rshift` |
| 29 | 0.89% | `libc.so.6` | `realloc` |
| 30 | 0.83% | `libgmp.so.10.5.0` | `__gmpq_clear` |
