# Changelog

All notable changes to TE441 are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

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
