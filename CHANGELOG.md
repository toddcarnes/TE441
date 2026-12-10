# Changelog

All notable changes to TE441 are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.3.0] - 2026-12-09

### Added
- **Optional Astronomical Companion Library (`te441_astro`):** Added a self-contained, zero-dependency pure-C17 companion library (`include/te441_astro.h`, `src/te441_astro_{time,frames,place,orbit}.c`, CMake targets `te441::te441_astro` and `te441::te441_astro_shared` when `TE441_BUILD_SHARED=ON`) valid across TE441's full 30,000-year span (`JED -3027215.5` to `7930192.5`):
  - **Time & Calendar:** `TeAstroCalendar` (`GREGORIAN`, `JULIAN`, `HISTORICAL`) ↔ JD/MJD with exact `int64_t` floor arithmetic for negative Julian Dates, `TAI ↔ TT`, and pure-periodic Fairhead & Bretagnon analytical `TT ↔ TDB`.
  - **Coordinate Frames & Long-Term Precession:** Alias-safe 3×3 matrix utilities, Cartesian ↔ Spherical (position + velocity), fixed J2000 Ecliptic & Galactic frames, **Vondrák, Capitaine & Wallace (2011/2012)** long-term precession (`±200,000 yr`, ICRS frame bias included), Earth nutation matrix + `te_astro_icrf_to_true_equ_matrix()`, and DE441 Lunar Principal Axes (PA) / Mean Earth (ME) / selenographic transforms.
  - **Sky Place & Geometry:** Iterative light-time correction (`te_astro_light_time()`), general-relativistic solar light deflection, special-relativistic annual aberration, one-call `te_astro_geocentric_place()` across `ICRF`, `MEAN_EQU`, `TRUE_EQU`, `MEAN_ECL`, and `TRUE_ECL`, numerically stable angular separation, and phase/elongation/illumination geometry.
  - **Astrodynamics:** `te_astro_gm_from_au3day2()` and osculating Keplerian elements (`te_astro_rv_to_kepler()` / `te_astro_kepler_to_rv()`) across elliptic, circular, equatorial, parabolic, and hyperbolic orbits.
- **Independent Verification Suite (`tests/test_te441_astro.c`):** Added CTest `te441_astro_suite` and `te441_astro_shared_suite` verifying against SOFA/ERFA Vondrák 2011 reference vectors, Vallado orbital test cases, and **23 official NASA/JPL Horizons** geocentric observer rows (`3000 BC` to `2200`) across `TE441p.bin`, `TE441c.bin`, and `DE441.eph`.
- **Benchmarks & SDK Packaging:** Added Section 4 (`te441_astro` NASA/JPL Horizons verification table) to `docs/BENCHMARKS.md`, and added `te441_astro` headers, sources, and static/shared CMake targets to `cmake --install` and Release SDK bundles.

## [1.2.0] - 2026-12-08

### Added
- **Opt-In Shared Libraries (`TE441_BUILD_SHARED`):** Added side-by-side shared library targets `te441_shared` (`te441::te441_shared`) and `de441_constants_shared` (`te441::de441_constants_shared`) with `OUTPUT_NAME` `te441` / `de441_constants` (`te441.dll`, `libte441.so`, `libte441.dylib`), ABI versioning (`VERSION 1.2.0`, `SOVERSION 1`), hidden internal symbol visibility (`C_VISIBILITY_PRESET hidden`), and non-colliding Windows import libraries (`te441_shared.lib`, `de441_constants_shared.lib`).
- **Standalone Export Macros (`TE441_API`, `DE441_CONST_API`):** Added self-contained inline symbol export macros to `include/te441.h` and `include/de441_constants.h` (empty for static builds, `__declspec(dllexport)`/`__declspec(dllimport)` for Windows DLLs, and `visibility("default")` for GCC/Clang shared libraries).
- **Shared ABI Verification Suite (`tests/test_te441_shared.c`):** Added CTest `te441_shared_suite` linked strictly against `te441::te441_shared` and `te441::de441_constants_shared` exercising all 19 public API symbols, enabled across all CI matrix legs and Release SDK builds.

### Changed
- **Position-Independent Static Libraries (`-fPIC`):** Enabled `POSITION_INDEPENDENT_CODE ON` on static `te441` and `de441_constants` so downstream shared libraries can link them statically on Linux/Unix.
- **Release SDK Bundles:** Prebuilt platform SDK archives (`linux-x64`, `macos-arm64`, `windows-x64`) now ship both static and shared libraries alongside their exported CMake targets.

## [1.1.0] - 2026-12-07

### Added
- **In-Memory Ephemeris Loading (`te_open_memory`):** Added `te_open_memory()` to `include/te441.h`, backed by an internal byte-source seam (`FILE*` streaming and memory-buffer adapters) in `src/te441.c` for zero-filesystem loading of `TE441p.bin`, `TE441c.bin`, standalone `.bin` payloads, and JPL DE binary files.
- **Named Status Codes (`TeStatus`, `te_status_name`):** Added the `TeStatus` enum (`TE_OK`, `TE_ERR_INVALID`, `TE_ERR_FORMAT`, `TE_ERR_NOMEM`, `TE_ERR_IO`) and `te_status_name()` diagnostic helper to `include/te441.h`, keeping all `int` return signatures 100% v1.x-compatible.
- **Single-Source Wire Format & Packer Module (`src/te441_format.h`, `src/te441_format.c`):** Centralized all on-disk payload structs, `TeFormatKind`, the 26-entry body catalog, and both in-memory and streaming bundle packers.
- **Hermetic CI Test Coverage:** Expanded `tests/test_te441.c` to exercise all formats (Chebyshev 3D/2D, standalone Poisson, `TE441c`/`TE441p` bundles, and synthetic JPL DE) in memory without temp files or multi-GB fixtures, and added `tests/test_generators.c` (`te441_generators` CTest target) covering `cheb_builder` and `gen_math` in-process.
- **Domain Glossary:** Added `GLOSSARY.md` defining core TE441 domain terminology.

### Fixed
- **End-to-End Error-Handling Hardening:** Fixed integer overflow and 32-bit truncation hazards in `te_pack_bundle_memory()` and `load_native_slot()`, zero-sized TOC bounds bypass, float-to-int clamping UB in Chebyshev/JPL evaluators, NaN eccentricity bypass in equinoctial Poisson, `te_eval_relative()` unmounted `target == center` check, container-span enforcement in `te_eval_nutation()`/`te_eval_libration()`, `examples/demo.c` JED parsing and comparison error reporting, and comprehensive allocation/I/O/solver/cleanup checks across all generators and `gen_math`.

### Changed
- **Consolidated Chebyshev & Poisson Generators (`tools/generators/`):**
  - Replaced the 13 per-body `build_*_cheb.c` generators with a unified `cheb_builder` library and `build_te441_cheb <body|all>` CLI backed by `te441`.
  - Extracted a shared `gen_math` numerical/spectral library (Cholesky/ridge, radix-2 FFT, Hann/NAFF refinement, equinoctial transforms, and `te441`-backed verification) and consolidated the 9 planetary Poisson generators into `build_inner_poisson <body|all>` and `build_outer_poisson <body|all>`.
  - Refactored `pack_te441`, `build_de441_constants`, `build_moon_poisson`, `build_nutation_poisson`, `build_libration_poisson`, and `gen_sun_poisson` to read JPL DE files dynamically through `te441` instead of hardcoded 1,018-double parsers.
- **Internal `te441.c` Cleanup:** Consolidated duplicated Poisson harmonic derivative loops and equinoctial basis calculations; removed unused `#include <stdio.h>` from `include/te441.h` and removed `-Wno-unused-result` from `CMakeLists.txt`.

## [1.0.0] - 2026-12-05

### Added
- **Universal ISO C17 Reader (`te441`):** Single zero-dependency reader (`include/te441.h`, `src/te441.c`) supporting `TE441c.bin`, `TE441p.bin`, all 26 standalone per-body `.bin` files, and official NASA/JPL binary ephemerides (`DE441.eph` and compatible `DE4xx`).
- **Complete 30,000-Year Coverage (`JED -3027215.5` to `7930192.5`, TDB, ICRF J2000.0):**
  - **Chebyshev Tier (`TE441c.bin`, `670.09 MB`):** `< 1.0 km` Max 3D error on all 11 native bodies, `< 0.40 mas` Max on Earth Nutations, and `< 7.69 mas` Max on Lunar Physical Librations.
  - **Poisson Tier (`TE441p.bin`, `905.75 KB`, tracked in `data/`):** `< 1.0"` RMS angular error on every planet, Moon, Earth Nutations (`0.0087"` RMS), and Lunar Physical Librations (`0.728"` RMS) with exact analytical velocities/rates.
- **Compiled 645-Constant Library (`de441_constants`):** Bit-exact (`0` ULP) export of all 645 JPL DE441 dynamical constants (`include/de441_constants.h`, `src/de441_constants.c`).
- **Body ID Compatibility:** Native 0-based `ipt[0..12]` mapping plus derived SSB Earth/Moon/SSB targets (`13..15`) and `te_body_from_pleph()` / `te_body_from_naif()` converters.
- **Reproducible Generators & Bundler (`tools/`):** All 27 portable ISO C17 generators and `pack_te441` to rebuild every `.bin` file directly from JPL's official `DE441.eph`.
- **Verification & Automation:** Portable CTest suite (`tests/test_te441.c`), CLI inspector/comparator (`examples/demo.c`), multi-OS GitHub Actions CI (`ci.yml`), and automated SDK release bundler (`release.yml`).
