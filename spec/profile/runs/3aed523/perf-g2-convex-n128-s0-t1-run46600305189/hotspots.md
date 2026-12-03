# Hot spots: `g2-convex-n128-s0`, 1 thread(s), solver `3aed523`

- Solver `3aed5238628063a8dfb73d2dc490761b0ec39c7a`; build: Release -O3 -fno-omit-frame-pointer, g++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0, libflint-dev=3.0.1-3.1build1 libgmp-dev=2:6.3.0+dfsg-2ubuntu6.1 libmpfr-dev=4.2.1-1build1.1 , ubuntu24 20261122.23.1, 4 vCPU
- `largest()` time reported by the benchmark under perf: **135.02 s** (area 1.999913, type F); wall time of the whole process under perf 137.0 s
- perf version 7.0.14, `-F 999 --call-graph fp`; 134K samples of `cpu/cycles/P`, event count (approx.) 493,201,140,066
- Record: `perf record -F 999 --call-graph fp -o <out>/perf.data -- <build>/choi_benchmark <out>/case.txt 1 1`
- Report: `perf report --stdio --no-children --sort dso,symbol` (self) and `perf report --stdio --children --sort dso,symbol -g none` (inclusive), `--percent-limit 0.3`
- Case file SHA-256 `60d37dc025558e5ceae61664e474e0ff53f7f2079a8e8b7408285e8d3f520e98`; binary SHA-256 `4f45437e4ff30ae712ab51b5564788ddd24b8e54feef5285b74c18a8ad3d1e47`
- Percentages are perf's overhead: shares of the sampled `cpu/cycles/P` periods, i.e. estimated shares of CPU cycles, not of sample counts. Share × event count estimates the cycles.

## Estimated CPU-cycle share per object

| Share | Object |
| ---: | --- |
| 48.06% | `libflint.so.18.0.1` |
| 31.11% | `libgmp.so.10.5.0` |
| 15.04% | `libc.so.6` |
| 3.88% | `choi_benchmark` |
| 0.61% | `[kernel.kallsyms]` |
| 0.61% | `ld-linux-x86-64.so.2` |
| 0.37% | `libmpfr.so.6.2.1` |
| 0.30% | `libstdc++.so.6.0.33` |
| 0.01% | `libm.so.6` |
| 0.00% | `[kvm]` |

## Solver functions by inclusive cycle share (top 30)

Cycles in the function and everything it calls, including GMP/FLINT. Entry points (`main`, `_start`) are omitted; rows below 1% are not listed.

| # | Inclusive | Self | Object | Function |
| ---: | ---: | ---: | --- | --- |
| 1 | 95.43% | 0.00% | `choi_benchmark` | `choi::largest_all()` |
| 2 | 94.66% | 0.01% | `choi_benchmark` | `choi::TypeF::run()` |
| 3 | 75.43% | 0.01% | `choi_benchmark` | `choi::TypeF::generate()` |
| 4 | 74.67% | 0.02% | `choi_benchmark` | `choi::TypeF::generate()::{lambda()#1}::operator()() const` |
| 5 | 72.82% | 0.06% | `choi_benchmark` | `choi::TypeF::generate()::{lambda()#1}::operator()() const::{lambda()#1}::operator()() const` |
| 6 | 64.05% | 0.04% | `choi_benchmark` | `choi::roots_in_quadrant()` |
| 7 | 63.88% | 1.60% | `choi_benchmark` | `choi::RealRoot::real_roots()` |
| 8 | 16.61% | 0.01% | `choi_benchmark` | `choi::TypeF::evaluate() const` |
| 9 | 7.84% | 0.00% | `choi_benchmark` | `choi::value_at()` |
| 10 | 6.47% | 0.00% | `choi_benchmark` | `choi::operator/()` |
| 11 | 4.57% | 0.09% | `choi_benchmark` | `choi::operator*()` |
| 12 | 3.64% | 0.02% | `choi_benchmark` | `choi::operator-()` |
| 13 | 3.39% | 0.05% | `choi_benchmark` | `choi::operator+()` |
| 14 | 2.45% | 0.00% | `choi_benchmark` | `choi::FieldValue::polynomial()` |
| 15 | 2.10% | 0.00% | `choi_benchmark` | `void choi::parallel_for<...>()` |
| 16 | 2.10% | 0.01% | `choi_benchmark` | `choi::TypeF::stage_bounds() const` |
| 17 | 2.09% | 0.00% | `choi_benchmark` | `choi::TypeF::bc_polys() const` |
| 18 | 2.07% | 0.01% | `choi_benchmark` | `void std::vector<...>::_M_realloc_insert<...>()` |
| 19 | 1.97% | 0.00% | `choi_benchmark` | `choi::TypeF::bc_polys() const::{lambda()#1}::operator()() const` |
| 20 | 1.95% | 0.03% | `choi_benchmark` | `choi::local_lin()` |
| 21 | 1.94% | 0.00% | `choi_benchmark` | `choi::TypeF::feasible_by_rays() const` |
| 22 | 1.81% | 0.00% | `choi_benchmark` | `choi::TypeF::area() const` |
| 23 | 1.73% | 0.06% | `choi_benchmark` | `std::vector<...>::vector()` |
| 24 | 1.61% | 0.14% | `choi_benchmark` | `choi::RealRoot::real_roots()::{lambda()#1}::operator()() const` |
| 25 | 1.35% | 0.00% | `choi_benchmark` | `choi::isolate_condition_angles()` |
| 26 | 1.31% | 0.01% | `choi_benchmark` | `choi::TypeF::rect() const` |
| 27 | 1.27% | 0.00% | `choi_benchmark` | `choi::TypeF::compute_rect() const` |
| 28 | 1.09% | 0.01% | `choi_benchmark` | `choi::fdetail::reduce()` |
| 29 | 1.06% | 0.00% | `choi_benchmark` | `choi::operator*()` |
| 30 | 1.06% | 0.09% | `choi_benchmark` | `std::vector<...>::~vector()` |

## Library functions by inclusive cycle share (top 15)

The GMP / FLINT / libc entry points the solver spends its cycles in.

| # | Inclusive | Self | Object | Function |
| ---: | ---: | ---: | --- | --- |
| 1 | 48.11% | 0.05% | `libflint.so.18.0.1` | `qqbar_roots_fmpz_poly` |
| 2 | 23.06% | 0.27% | `libflint.so.18.0.1` | `_acb_poly_find_roots` |
| 3 | 21.64% | 0.82% | `libflint.so.18.0.1` | `_acb_poly_refine_roots_durand_kerner` |
| 4 | 12.29% | 0.19% | `libflint.so.18.0.1` | `_acb_poly_validate_roots` |
| 5 | 12.05% | 6.48% | `libflint.so.18.0.1` | `_arf_add_mpn` |
| 6 | 10.88% | 0.11% | `libflint.so.18.0.1` | `_acb_poly_root_inclusion` |
| 7 | 8.16% | 0.43% | `libflint.so.18.0.1` | `_acb_poly_evaluate_mid` |
| 8 | 8.16% | 1.14% | `libgmp.so.10.5.0` | `__gmpz_gcd` |
| 9 | 8.15% | 7.20% | `libflint.so.18.0.1` | `_arf_set_round_mpn` |
| 10 | 7.61% | 2.49% | `libc.so.6` | `malloc` |
| 11 | 6.36% | 0.10% | `libflint.so.18.0.1` | `_qqbar_validate_uniqueness` |
| 12 | 5.86% | 2.11% | `libflint.so.18.0.1` | `arf_complex_mul` |
| 13 | 5.80% | 1.17% | `libflint.so.18.0.1` | `arf_add` |
| 14 | 5.50% | 0.00% | `libflint.so.18.0.1` | `fmpq_poly_xgcd` |
| 15 | 5.50% | 0.00% | `libflint.so.18.0.1` | `_fmpq_poly_xgcd` |

## All functions by self cycle share (top 30)

Where the cycles land. Almost all of it is arbitrary-precision arithmetic and allocation called from the solver functions above.

| # | Self | Object | Function |
| ---: | ---: | --- | --- |
| 1 | 7.20% | `libflint.so.18.0.1` | `_arf_set_round_mpn` |
| 2 | 6.48% | `libflint.so.18.0.1` | `_arf_add_mpn` |
| 3 | 4.80% | `libgmp.so.10.5.0` | `__gmpz_cmp` |
| 4 | 2.93% | `libgmp.so.10.5.0` | `__gmpn_hgcd2` |
| 5 | 2.53% | `libflint.so.18.0.1` | `arf_mul_rnd_down` |
| 6 | 2.49% | `libc.so.6` | `malloc` |
| 7 | 2.11% | `libflint.so.18.0.1` | `arf_complex_mul` |
| 8 | 1.69% | `libflint.so.18.0.1` | `_fmpz_clear_mpz` |
| 9 | 1.66% | `libgmp.so.10.5.0` | `__gmpn_mul_basecase` |
| 10 | 1.60% | `choi_benchmark` | `choi::RealRoot::real_roots()` |
| 11 | 1.57% | `libc.so.6` | `cfree` |
| 12 | 1.56% | `libflint.so.18.0.1` | `n_gcdinv` |
| 13 | 1.55% | `libflint.so.18.0.1` | `_arf_set_round_uiui` |
| 14 | 1.45% | `libgmp.so.10.5.0` | `__gmpn_copyi` |
| 15 | 1.17% | `libflint.so.18.0.1` | `arf_add` |
| 16 | 1.14% | `libgmp.so.10.5.0` | `__gmpz_gcd` |
| 17 | 1.13% | `libgmp.so.10.5.0` | `__gmpn_invert_limb` |
| 18 | 1.11% | `libflint.so.18.0.1` | `arf_sub` |
| 19 | 1.09% | `libgmp.so.10.5.0` | `__gmpn_gcd_11` |
| 20 | 1.05% | `libgmp.so.10.5.0` | `__gmpn_mul_1` |
| 21 | 1.01% | `libgmp.so.10.5.0` | `__gmpn_divrem_1` |
| 22 | 0.98% | `libc.so.6` | `0x00000000000a9bc3` |
| 23 | 0.91% | `libflint.so.18.0.1` | `arf_div` |
| 24 | 0.85% | `libflint.so.18.0.1` | `arb_mul_arf` |
| 25 | 0.83% | `libc.so.6` | `0x00000000000a9d21` |
| 26 | 0.82% | `libflint.so.18.0.1` | `_acb_poly_refine_roots_durand_kerner` |
| 27 | 0.80% | `libflint.so.18.0.1` | `arb_set` |
| 28 | 0.76% | `libgmp.so.10.5.0` | `__gmpn_gcd_22` |
| 29 | 0.76% | `libgmp.so.10.5.0` | `__gmpz_mul` |
| 30 | 0.75% | `libgmp.so.10.5.0` | `__gmpn_mod_1_1p` |
