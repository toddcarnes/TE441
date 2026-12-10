# TE441

[![CI](https://github.com/toddcarnes/TE441/actions/workflows/ci.yml/badge.svg)](https://github.com/toddcarnes/TE441/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/toddcarnes/TE441)](https://github.com/toddcarnes/TE441/releases)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Compact, standalone ISO C17 solar system ephemeris bundles (**`TE441c.bin`** & **`TE441p.bin`**) and a universal zero-dependency C17 reader covering **100% of JPL DE441** across its full ~30,000-year span (`JED -3027215.5` to `7930192.5`, TDB, ICRF J2000.0): all 11 celestial bodies, Earth Nutations, Lunar Physical Librations, and all 645 dynamical constants.

## Highlights

- **Complete DE441 Replacement in Two Tiers:**
  - **`TE441c.bin` (~670.09 MB, ~4.2× smaller than `DE441.eph`):** Segmented Chebyshev polynomials with per-body optimal step sizes (`24 d` to `5,632 d`). Achieves **`< 1.0 km` Max** 3D position error on all 11 native bodies, **`< 0.40 mas` Max** on Earth Nutations, and **`< 7.69 mas` Max** (~6.5 cm selenographic) on Lunar Librations over 30,000 years.
  - **`TE441p.bin` (~905.75 KB, ~3,100× smaller than `DE441.eph`, committed in `data/`):** Analytical Poisson series for the entire 30,000-year solar system in **under 1 MB**. Achieves **`< 1.0"` RMS** angular error on every planet, Moon, Earth Nutations (`0.0087"` RMS), and Lunar Physical Librations (`0.728"` RMS) with exact analytical velocities and rates.
- **One Universal C17 Reader (`te441`):** Auto-detects by magic header and transparently evaluates:
  1. Combined Chebyshev bundle (`TE441c.bin`)
  2. Combined Poisson bundle (`TE441p.bin`)
  3. Any of the 26 standalone per-body Chebyshev or Poisson `.bin` files
  4. **Official JPL binary ephemerides (`DE441.eph` and compatible `DE4xx`)** for direct side-by-side comparison using identical code
- **All 645 Exact DE441 Constants:** Embedded bit-for-bit (`0` ULP) inside `TE441c.bin`, `TE441p.bin`, and also compiled into the zero-file `de441_constants` C17 library (`include/de441_constants.h`).
- **Zero External Dependencies:** Pure ISO C17 (`-std=c17`), requiring only `<math.h>`. Supports both `< 15 KB` RAM streaming (`TE_LOAD_STREAM`) and full-RAM zero-I/O mode (`TE_LOAD_MEMORY`).

## Choosing the Right Version (Use Cases)

All variants share the exact same C17 API (`te441.h`), so you can prototype with `TE441p.bin` and switch to `TE441c.bin` or `DE441.eph` by changing a single filename:

- **`TE441p.bin` — Combined Poisson Bundle (`905.75 KB`, committed in `data/`):**
  - *Best for:* Planetarium & sky-chart apps, mobile/desktop/WebAssembly/browser tools, telescope GoTo/hand-controllers, embedded & IoT hardware, educational & historical astronomy simulations (13,000 BC – AD 17,000), games/visualizers, and lightweight CI/unit tests.
  - *Why:* Fits the entire 30,000-year solar system (11 bodies + nutations + lunar librations + 645 constants) in **under 1 MB** of disk/RAM with zero disk I/O and sub-arcsecond (`< 0.0003°`) RMS angular accuracy.
- **`TE441c.bin` — Combined Chebyshev Bundle (`670.09 MB`, GitHub Releases):**
  - *Best for:* Astrodynamics & spacecraft trajectory design, precision telescope pointing, asteroid occultation & solar/lunar eclipse timing, selenographic/lunar-surface positioning (`< 7 cm` max libration error), radar/VLBI observation planning, and high-precision offline archives.
  - *Why:* Sub-kilometer max 3D position error and sub-milliarcsecond planetary angular agreement with DE441 across all 30,000 years at **~4.2× smaller** size than `DE441.eph`, streaming on demand in **< 15 KB of RAM** (`TE_LOAD_STREAM`) or preloading for zero disk I/O (`TE_LOAD_MEMORY`).
- **Standalone Per-Body `.bin` Files (GitHub Releases):**
  - *Best for:* Single-target or mission-specific tools where bundling the entire solar system is unnecessary—for example, a Mars transfer simulator needing only `mars.bin` (`14.4 MB`) + `emb.bin` (`20.6 MB`) + `sun.bin` (`18.6 MB`), or a lunar calendar/almanac needing only `moon_poisson.bin` (`80.2 KB`) + `emb_poisson.bin` (`69.0 KB`).
- **`de441_constants` — Compiled Constants Library (no data file required):**
  - *Best for:* Numerical N-body integrators and physics code that only need JPL DE441's 645 exact dynamical constants (`AU`, `EMRAT`, `CLIGHT`, `GMS`, `GM1..GM9`, gravity harmonics, 343 asteroid masses) with zero runtime file I/O.
- **`te441_astro` — Optional Pure-C17 Astronomical Companion (`include/te441_astro.h`, CMake target `te441::te441_astro`):**
  - *Best for:* Callers who want zero-dependency, 30,000-year-valid time conversions (Gregorian/Julian/Historical calendar ↔ JD/MJD including negative JDs, `TAI ↔ TT`, analytical `TT ↔ TDB`), **Vondrák et al. (2011/2012)** long-term precession (`±200,000 yr`), nutation & DE441 Lunar PA/ME/selenographic frames, iterative light-time & geocentric astrometric/apparent RA/Dec, phase/elongation geometry, and osculating Keplerian elements without pulling in external libraries. *(UTC leap seconds, UT1/ΔT, and topocentric Alt/Az are deliberately left to ERFA or NOVAS.)*
- **Official JPL `DE441.eph` (`~2.79 GB`, downloaded from NASA/JPL SSD):**
  - *Best for:* Reference auditing, side-by-side verification of `TE441c`/`TE441p`, or meter-level work where even sub-kilometer Chebyshev differences matter.

## Ephemeris Tables (Verified Across 50,000 Off-Grid Epochs vs. `DE441.eph`)

### 1. Chebyshev Ephemerides (`TE441c.bin` & Standalone `data/Chebyshev/*.bin`)

| Slot | Target & Frame | File (`Magic`) | Size | Segments (`block` × `nc`) | 3D Position Error (RMS / Max) | Angular Error (RMS / Max) | Velocity / Rate RMS |
| :---: | :--- | :--- | ---: | :--- | :--- | :--- | ---: |
| `0` | **Mercury** (SSB) | `mercury.bin` (`MERCCHEB`) | `117.56 MB` | `171,210 × 64 d`, `nc=30` | `0.204 km` / `0.938 km` | `1.60e-7°` (`0.000575"`) / `1.13e-6°` (`0.004075"`) | `4.15e-6 km/s` |
| `1` | **Venus** (SSB) | `venus.bin` (`VENUCHEB`) | `24.12 MB` | `52,680 × 208 d`, `nc=20` | `0.057 km` / `0.417 km` | `2.14e-8°` (`0.000077"`) / `2.14e-7°` (`0.000771"`) | `1.99e-7 km/s` |
| `2` | **EMB** (SSB) | `emb.bin` (`EMB_CHEB`) | `20.57 MB` | `42,803 × 256 d`, `nc=21` | `0.122 km` / `0.858 km` | `3.17e-8°` (`0.000114"`) / `2.79e-7°` (`0.001004"`) | `3.69e-7 km/s` |
| `3` | **Mars** (SSB) | `mars.bin` (`MARSCHEB`) | `14.37 MB` | `28,535 × 384 d`, `nc=22` | `0.072 km` / `0.652 km` | `1.25e-8°` (`0.000045"`) / `1.23e-7°` (`0.000443"`) | `1.49e-7 km/s` |
| `4` | **Jupiter** (SSB bary) | `jupiter.bin` (`JUPTCHEB`) | `4.65 MB` | `10,701 × 1,024 d`, `nc=19` | `0.081 km` / `0.373 km` | `3.45e-9°` (`0.000012"`) / `1.95e-8°` (`0.000070"`) | `4.57e-8 km/s` |
| `5` | **Saturn** (SSB bary) | `saturn.bin` (`SATRCHEB`) | `2.33 MB` | `5,351 × 2,048 d`, `nc=19` | `0.048 km` / `0.369 km` | `1.17e-9°` (`0.000004"`) / `1.29e-8°` (`0.000046"`) | `1.65e-8 km/s` |
| `6` | **Uranus** (SSB bary) | `uranus.bin` (`URANCHEB`) | `1.16 MB` | `2,676 × 4,096 d`, `nc=19` | `0.155 km` / `0.840 km` | `1.95e-9°` (`0.000007"`) / `1.27e-8°` (`0.000046"`) | `2.91e-8 km/s` |
| `7` | **Neptune** (SSB bary) | `neptune.bin` (`NEPTCHEB`) | `903.3 KB` | `2,141 × 5,120 d`, `nc=18` | `0.157 km` / `0.825 km` | `1.23e-9°` (`0.000004"`) / `8.08e-9°` (`0.000029"`) | `2.18e-8 km/s` |
| `8` | **Pluto** (SSB bary) | `pluto.bin` (`PLUTCHEB`) | `821.0 KB` | `1,946 × 5,632 d`, `nc=18` | `0.111 km` / `0.815 km` | `8.33e-10°` (`0.000003"`) / `7.73e-9°` (`0.000028"`) | `1.43e-8 km/s` |
| `9` | **Moon** (Geocentric) | `moon.bin` (`MOONCHEB`) | `181.13 MB` | `304,373 × 36 d`, `nc=26` | `0.139 km` / `0.759 km` | `1.48e-5°` (`0.053301"`) / `1.16e-4°` (`0.417032"`) | `4.04e-6 km/s` |
| `10` | **Sun** (SSB) | `sun.bin` (`SUN_CHEB`) | `18.61 MB` | `42,803 × 256 d`, `nc=19` | `0.325 km` / `0.830 km` | `1.24e-7°` (`0.00045"`) / `3.18e-7°` (`0.00114"`) at 1 AU\* | `8.93e-7 km/s` |
| `11` | **Earth Nutations** | `nutation.bin` (`NUT_CHEB`) | `111.46 MB` | `456,559 × 24 d`, `nc=16` | *(angles: Δψ, Δε)* | `2.02e-8°` (`0.073 mas`) / `1.11e-7°` (`0.399 mas`) | `2.05e-9 "/s` |
| `12` | **Lunar Librations** | `libration.bin` (`LIBRCHEB`) | `172.42 MB` | `342,419 × 32 d`, `nc=22` | *(~`0.9 cm` / `6.5 cm` lunar surface)* | `3.05e-7°` (`1.10 mas`) / `2.14e-6°` (`7.69 mas`) | `3.14e-8 "/s` |
| — | **Combined Bundle** | **`TE441c.bin`** (`TE441C\0\0`) | **`670.09 MB`** | All 13 series + 645 constants | **All 11 native bodies `< 1.0 km` Max** | **Sub-mas planets; `0.40 mas` nut; `7.69 mas` libr** | — |

### 2. Poisson Ephemerides (`TE441p.bin` & Standalone `data/Poisson/*.bin`)

| Slot | Target & Frame | File (`Magic`) | Size | Analytical Model | 3D Position Error (RMS / Max) | Angular Error (RMS / Max) | Velocity / Rate RMS |
| :---: | :--- | :--- | ---: | :--- | :--- | :--- | ---: |
| `0` | **Mercury** (SSB) | `mercury_poisson.bin` (`MERCPOIS`) | `45.4 KB` | Helio equin `deg=8` (`125`f) + Sun reflex | `93.7 km` / `386.6 km` | `7.50e-5°` (`0.270"`) / `4.57e-4°` (`1.645"`) | `7.49e-5 km/s` |
| `1` | **Venus** (SSB) | `venus_poisson.bin` (`VENUPOIS`) | `63.2 KB` | Helio equin `deg=6` (`222`f) + Sun reflex | `201.8 km` / `696.8 km` | `9.24e-5°` (`0.333"`) / `3.67e-4°` (`1.320"`) | `1.55e-4 km/s` |
| `2` | **EMB** (SSB) | `emb_poisson.bin` (`EMB_POIS`) | `69.0 KB` | Helio equin `deg=6` (`254`f) + Sun reflex | `210.3 km` / `748.4 km` | `6.98e-5°` (`0.251"`) / `2.91e-4°` (`1.047"`) | `1.49e-4 km/s` |
| `3` | **Mars** (SSB) | `mars_poisson.bin` (`MARSPOIS`) | `82.7 KB` | Helio equin `deg=6` (`308`f) + Sun reflex | `318.8 km` / `1,459.0 km` | `7.20e-5°` (`0.259"`) / `4.09e-4°` (`1.471"`) | `1.15e-4 km/s` |
| `4` | **Jupiter** (SSB bary) | `jupiter_poisson.bin` (`JUPTPOIS`) | `103.4 KB` | SSB equin `deg=6` (`484`f / `2,043` cols) | `2,088.0 km` / `13,441.0 km` | `1.37e-4°` (`0.495"`) / `1.00e-3°` (`3.607"`) | `1.06e-4 km/s` |
| `5` | **Saturn** (SSB bary) | `saturn_poisson.bin` (`SATRPOIS`) | `119.4 KB` | SSB equin `deg=6` (`556`f / `2,361` cols) | `7,050.7 km` / `43,451.8 km` | `2.57e-4°` (`0.925"`) / `1.72e-3°` (`6.188"`) | `3.09e-4 km/s` |
| `6` | **Uranus** (SSB bary) | `uranus_poisson.bin` (`URANPOIS`) | `112.8 KB` | SSB equin `deg=5` (`544`f / `2,224` cols) | `4,797.0 km` / `25,706.0 km` | `8.55e-5°` (`0.308"`) / `5.36e-4°` (`1.931"`) | `8.13e-5 km/s` |
| `7` | **Neptune** (SSB bary) | `neptune_poisson.bin` (`NEPTPOIS`) | `29.2 KB` | SSB equin `deg=5` (`143`f / `574` cols) | `13,474.3 km` / `52,336.1 km` | `1.60e-4°` (`0.576"`) / `6.71e-4°` (`2.417"`) | `1.15e-4 km/s` |
| `8` | **Pluto** (SSB bary) | `pluto_poisson.bin` (`PLUTPOIS`) | `112.2 KB` | SSB equin `deg=5` (`538`f / `2,212` cols) | `18,939.7 km` / `82,364.8 km` | `1.73e-4°` (`0.621"`) / `9.61e-4°` (`3.460"`) | `3.02e-4 km/s` |
| `9` | **Moon** (Geocentric) | `moon_poisson.bin` (`MOONPOIS`) | `80.2 KB` | Ecliptic-of-date Delaunay `arg_deg=12` (`718` terms) | `1.374 km` / `11.515 km` | `1.99e-4°` (`0.716"`) / `1.82e-3°` (`6.545"`) | `4.84e-6 km/s` |
| `10` | **Sun** (SSB) | `sun_poisson.bin` (`SUN_POIS`) | `4.6 KB` | 3-axis Cartesian harmonics (`64` terms/axis) | `853.5 km` / `5,190.5 km` | `3.27e-4°` (`1.18"`) / `1.99e-3°` (`7.16"`) at 1 AU\* | `2.01e-5 km/s` |
| `11` | **Earth Nutations** | `nutation_poisson.bin` (`NUT_POIS`) | `5.1 KB` | IAU 1980 Delaunay `arg_deg=3` (`67` terms) | *(angles: Δψ, Δε)* | `2.42e-6°` (`0.0087"`) / `7.61e-6°` (`0.0274"`) | `7.19e-9 "/s` |
| `12` | **Lunar Librations** | `libration_poisson.bin` (`LIBRPOIS`) | `68.2 KB` | Delaunay + Chandler wobble `arg_deg=12` (`379` terms) | *(~`6.1 m` / `32 m` lunar surface)* | `2.02e-4°` (`0.7279"`) / `1.06e-3°` (`3.8332"`) | `2.02e-6 "/s` |
| — | **Combined Bundle** | **`TE441p.bin`** (`TE441P\0\0`) | **`905.75 KB`** | All 13 series + 645 constants | **All analytical velocities** | **All planets, Moon, nut & libr `< 1.0"` (`< 2.8e-4°`) RMS** | — |

*\*The Sun orbits within ~0.01 AU of the SSB origin, so barycentric direction angles near `r -> 0` are not sky angles; the angular values listed for the Sun are its equivalent apparent sky error seen from Earth at 1 AU (`dr / 1 AU`). Additional notes are in `docs/BENCHMARKS.md`.*

## Data Files, Releases & Regenerating from `DE441.eph`

To keep the Git repository lightweight and avoid GitHub's 100 MB file-size limit, binary ephemeris files are split cleanly across three places:

| File(s) | Size | Where to Get It | Tracked in Git? |
| :--- | ---: | :--- | :---: |
| **`data/TE441p.bin`** | `905.75 KB` | Included directly in this repository (`data/`) so clones and CI work out of the box | **Yes** |
| **`data/SHA256SUMS.txt`** | `2.5 KB` | Included directly in this repository (`data/`) for verifying all 28 `.bin` files | **Yes** |
| **`data/TE441c.bin`** & 26 individual `data/{Chebyshev,Poisson}/*.bin` | `670.09 MB` (bundle) | Download prebuilt assets from **GitHub Releases**, or regenerate locally with `-DTE441_BUILD_GENERATORS=ON` | **No** (`.gitignore`d) |
| **`DE441.eph`** (official JPL reference) | `~2.79 GB` | Download directly from NASA/JPL SSD: https://ssd.jpl.nasa.gov/ftp/eph/planets/Linux/de441/ (`linux_m13000p17000.441` → rename to `DE441.eph`) | **No** (`.gitignore`d) |

### Building & Testing (Default — Uses Included `data/TE441p.bin`)

    cmake -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build --config Release
    ctest --test-dir build -C Release --output-on-failure

To also build shared libraries (`te441.dll` / `libte441.so` / `libte441.dylib` and `de441_constants` via CMake targets `te441::te441_shared` and `te441::de441_constants_shared`) alongside the default `-fPIC` static libraries:

    cmake -B build -DCMAKE_BUILD_TYPE=Release -DTE441_BUILD_SHARED=ON
    cmake --build build --config Release
    ctest --test-dir build -C Release --output-on-failure

Run the included CLI demo (inspect `data/TE441p.bin`, or compare any two files at any JED):

    # Windows (MSVC)
    .\build\Release\te441_demo.exe data\TE441p.bin
    .\build\Release\te441_demo.exe data\TE441c.bin DE441.eph 2451545.0

    # Linux / macOS
    ./build/te441_demo data/TE441p.bin
    ./build/te441_demo data/TE441c.bin DE441.eph 2451545.0

*(When `DE441.eph` and `data/TE441c.bin` are also placed in the repository root / `data/`, `ctest` automatically runs the extended 5,000-epoch direct-`DE441.eph` verification across all 15 targets and all 645 constants.)*

### Regenerating All `.bin` Files Locally from JPL `DE441.eph`

If you want to rebuild `data/TE441c.bin`, `data/TE441p.bin`, or any individual per-body `.bin` file yourself from JPL's official `DE441.eph`:

    # 1. Place JPL's DE441 binary at ./DE441.eph, then configure with generators enabled
    cmake -B build -DCMAKE_BUILD_TYPE=Release -DTE441_BUILD_GENERATORS=ON
    cmake --build build --config Release

    # 2. Run any generator from the repository root (outputs to data/Chebyshev/ or data/Poisson/
    #    automatically; optional CLI args: [de441.eph] [out_path])
    ./build/build_te441_cheb mars      # -> data/Chebyshev/mars.bin (or `all`)
    ./build/build_inner_poisson mars   # -> data/Poisson/mars_poisson.bin (or `all`)
    ./build/build_outer_poisson pluto  # -> data/Poisson/pluto_poisson.bin (or `all`)
    ./build/build_moon_poisson         # -> data/Poisson/moon_poisson.bin
    ./build/build_libration_poisson    # -> data/Poisson/libration_poisson.bin (reads moon_poisson.bin)

    # 3. Once all 13 Chebyshev or 13 Poisson .bin files exist, pack the combined bundles:
    ./build/pack_te441 DE441.eph data  # -> data/TE441c.bin and data/TE441p.bin

*(On Windows MSVC, executables live under `.\build\Release\`. Note that `build_libration_poisson` reuses the degree-12 Delaunay argument polynomials from `data/Poisson/moon_poisson.bin`, so run `build_moon_poisson` before `build_libration_poisson`.)*

## Quick Start (C17)

    #include "te441.h"
    #include <stdio.h>

    int main(void) {
        TeEph eph;
        /* Works identically on TE441p.bin, TE441c.bin, DE441.eph, or any single-body .bin */
        int rc = te_open("data/TE441p.bin", TE_LOAD_AUTO, &eph);
        if (rc != TE_OK) {
            fprintf(stderr, "Failed to open ephemeris: %s\n", te_status_name(rc));
            return 1;
        }

        double pos_km[3], vel_kms[3];
        /* Geocentric Mars at J2000.0 (pass NULL for vel_kms if only position is needed) */
        rc = te_eval_relative(&eph, TE_BODY_MARS, TE_BODY_EARTH_SSB, 2451545.0, pos_km, vel_kms);
        if (rc != TE_OK) {
            fprintf(stderr, "Failed to evaluate ephemeris: %s\n", te_status_name(rc));
            te_close(&eph);
            return 1;
        }

        printf("Mars (geo) pos: %.3f, %.3f, %.3f km\n", pos_km[0], pos_km[1], pos_km[2]);
        printf("Mars (geo) vel: %.6f, %.6f, %.6f km/s\n", vel_kms[0], vel_kms[1], vel_kms[2]);

        te_close(&eph);
        return 0;
    }

## Body IDs & Differences / Gotchas vs. Official `DE441.eph`

`TeBodyId` mirrors `DE441.eph`'s 0-based `ipt[0..12]` table verbatim, with derived convenience targets `13..15` plus `te_body_from_pleph()` and `te_body_from_naif()` converters:

| `TeBodyId` | ID | JPL `PLEPH` | NAIF / SPICE | Frame / Quantity |
| :--- | :---: | :---: | :---: | :--- |
| `TE_BODY_MERCURY` | `0` | `1` | `1` / `199` | Planet center, SSB ICRF |
| `TE_BODY_VENUS` | `1` | `2` | `2` / `299` | Planet center, SSB ICRF |
| `TE_BODY_EMB` | `2` | `13` | `3` | Earth-Moon Barycenter, SSB ICRF |
| `TE_BODY_MARS` | `3` | `4` | `4` / `499` | Planet center, SSB ICRF |
| `TE_BODY_JUPITER` | `4` | `5` | `5` / `599` | System barycenter, SSB ICRF |
| `TE_BODY_SATURN` | `5` | `6` | `6` / `699` | System barycenter, SSB ICRF |
| `TE_BODY_URANUS` | `6` | `7` | `7` / `799` | System barycenter, SSB ICRF |
| `TE_BODY_NEPTUNE` | `7` | `8` | `8` / `899` | System barycenter, SSB ICRF |
| `TE_BODY_PLUTO` | `8` | `9` | `9` / `999` | System barycenter, SSB ICRF |
| `TE_BODY_MOON_GEO` | `9` | *(10 rel. 3)* | *(301 rel. 399)* | Moon center, **Geocentric** ICRF |
| `TE_BODY_SUN` | `10` | `11` | `10` | Sun center, SSB ICRF |
| `TE_BODY_NUTATION` | `11` | `14` | — | Earth Nutations (Δψ, Δε) (rad, IAU 1980) |
| `TE_BODY_LIBRATION` | `12` | `15` | — | Lunar Librations (φ, θ, ψ) (rad, 3-1-3 PA) |
| `TE_BODY_EARTH_SSB` | `13` | `3` | `399` | Derived Earth center, SSB ICRF (needs EMB + Moon) |
| `TE_BODY_MOON_SSB` | `14` | `10` | `301` | Derived Moon center, SSB ICRF (needs EMB + Moon) |
| `TE_BODY_SSB` | `15` | `12` | `0` | Solar System Barycenter origin `(0, 0, 0)` |

Key gotchas to keep in mind:
- **EMB (`2`) vs. Earth (`13`) and Geocentric Moon (`9`) vs. Moon SSB (`14`):** Just like `DE441.eph`'s `ipt[]`, slot `2` is EMB and slot `9` is Geocentric Moon. Use `TE_BODY_EARTH_SSB` (`13`) or `TE_BODY_MOON_SSB` (`14`) (or `te_body_from_pleph()` / `te_body_from_naif()`) for SSB Earth/Moon states.
- **Outer Planet Barycenters vs. Inner Planet Centers:** Matching DE441, bodies `4..8` are system barycenters while `0, 1, 3` are planet centers. `te_body_from_naif()` maps both `5..9` and `599..999` to the DE441 barycenter slot.
- **Variable Per-Body Step Sizes:** `TE441c.bin` uses body-major independent streams (`block_days` from `24 d` to `5,632 d`) rather than JPL's interleaved 32-day records. `te_open()` handles both identically.
- **No `TT-TDB` or Mantle Angular Velocity:** Standard `1,018`-double `DE441.eph` ends after `ipt[12]` (Lunar Librations) and omits optional `ipt[13..14]`.
- **Thread Safety:** `TE_LOAD_MEMORY` (always used for `TE441p.bin`) is read-only safe across threads. In streaming mode (`TE_LOAD_STREAM` or `DE441.eph`), open one `TeEph` handle per thread or serialize calls.

## Repository Structure

    .
    ├── .github/
    │   ├── RELEASE_TEMPLATE.md    # Release notes & download guide template
    │   └── workflows/
    │       ├── ci.yml             # Multi-OS CI (Linux GCC/Clang, macOS Clang, Windows MSVC)
    │       └── release.yml        # Tag-triggered SDK bundler & draft GitHub Release workflow
    ├── CMakeLists.txt             # Top-level CMake build, install & CTest configuration
    ├── LICENSE                    # MIT License
    ├── CITATION.cff               # Citation metadata (TE441 & JPL DE441)
    ├── CHANGELOG.md               # Release history
    ├── CONTRIBUTING.md            # Contribution & verification guidelines
    ├── include/
    │   ├── te441.h                # Universal ephemeris reader public header
    │   ├── de441_constants.h      # Compiled 645-constant header (zero-file option)
    │   └── te441_astro.h          # Optional 30,000-yr astro math companion header
    ├── src/
    │   ├── te441.c                # Universal reader implementation
    │   ├── te441_format.h         # Internal wire format, catalog & packer interface
    │   ├── te441_format.c         # Single-source catalog & bundle packer
    │   ├── de441_constants.c      # Compiled 645-constant table
    │   └── te441_astro_*.c        # Optional astro companion (time, frames, place, orbit)
    ├── examples/demo.c            # CLI inspector and file-vs-file comparison tool
    ├── tests/
    │   ├── test_te441.c           # Portable CTest verification suite
    │   └── test_generators.c      # In-process CTest suite for cheb_builder & gen_math
    ├── tools/
    │   ├── pack_te441.c           # Packs TE441c.bin & TE441p.bin from per-body binaries
    │   └── generators/            # C17 fitting & compression generators (from DE441.eph)
    ├── data/
    │   ├── TE441p.bin             # Complete 30,000-yr Poisson bundle (905.75 KB)
    │   └── SHA256SUMS.txt         # SHA-256 checksums for all 28 release binaries
    └── docs/
        ├── FORMAT.md              # Binary container & payload specifications
        └── BENCHMARKS.md          # Complete 50,000-epoch accuracy & size benchmarks

## License

MIT License — see `LICENSE`. Ephemeris data is derived from NASA/JPL DE441 (public domain / JPL Solar System Dynamics).
