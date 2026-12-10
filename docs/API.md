# TE441 C17 API Reference & Usage Guide

TE441 ships three zero-dependency ISO C17 libraries (all available as both static and opt-in shared libraries via `-DTE441_BUILD_SHARED=ON`):

| Library | Header | CMake Target (Static / Shared) | Purpose |
| :--- | :--- | :--- | :--- |
| **`te441`** | `include/te441.h` | `te441::te441` / `te441::te441_shared` | Universal reader for `TE441c.bin`, `TE441p.bin`, standalone `.bin` payloads, and official JPL `DE441.eph` |
| **`de441_constants`** | `include/de441_constants.h` | `te441::de441_constants` / `te441::de441_constants_shared` | Zero-file compiled table of all 645 exact DE441 dynamical constants |
| **`te441_astro`** | `include/te441_astro.h` | `te441::te441_astro` / `te441::te441_astro_shared` | Optional pure-math 30,000-year time, precession, frame, apparent-place, lunar, and orbital companion |

---

## 1. Core Ephemeris Reader (`include/te441.h`)

### Opening, Evaluating, and Closing

- `te_open(path, mode, &eph)` — Auto-detects `TE441c.bin`, `TE441p.bin`, any of the 26 standalone `.bin` payloads, or official JPL `DE441.eph` (`DE4xx`).
- `te_open_memory(buf, size, mode, &eph)` — Opens any supported format directly from a caller-owned memory buffer (zero filesystem I/O).
- `te_close(&eph)` — Releases all resources (safe on zero-initialized or already-closed handles).
- `te_has_body(&eph, body_id)` — Returns non-zero if `body_id` (including derived SSB targets) can be evaluated.
- `te_eval_body(&eph, body_id, jed, pos_km, vel_kms)` — Evaluates position (`km`) and optional velocity (`km/s`, pass `NULL` if unneeded) at Julian Ephemeris Date `jed` (TDB) in ICRF J2000.0.
- `te_eval_relative(&eph, target, center, jed, pos_km, vel_kms)` — Evaluates `target - center` in ICRF J2000.0, using a direct lossless path via `TE_BODY_MOON_GEO` for Earth↔Moon.
- `te_eval_nutation(&eph, jed, nut_rad, rate_rads)` — Evaluates Earth nutations `{ dpsi, deps }` (`rad`, `rad/s`, IAU 1980).
- `te_eval_libration(&eph, jed, euler_rad, rate_rads)` — Evaluates Lunar physical libration 3-1-3 PA Euler angles `{ phi, theta, psi }` (`rad`, `rad/s`).
- `te_const_count(&eph)`, `te_const_at(&eph, index)`, `te_const_find(&eph, name, &val)` — Accesses the 645 embedded DE441 constants.
- `te_status_name(rc)`, `te_body_name(body_id)`, `te_file_kind_name(kind)` — Human-readable diagnostic strings.

### Load Modes & Thread Safety

- **`TE_LOAD_AUTO`:** Loads payloads ≤ 64 MB into RAM (always RAM for Poisson / `TE441p.bin`); streams larger Chebyshev / JPL DE files on demand.
- **`TE_LOAD_STREAM`:** Streams Chebyshev / JPL DE records on demand in `< 15 KB` of RAM.
- **`TE_LOAD_MEMORY`:** Preloads native Chebyshev/Poisson payloads into RAM for zero disk I/O (official JPL DE always streams).
- **Thread safety:** Handles with `eph.info.in_memory != 0` (always true for `TE441p.bin` and `TE_LOAD_MEMORY`) are read-only safe across threads. In streaming mode (`TE_LOAD_STREAM` or `DE441.eph`), open one `TeEph` handle per thread or serialize calls.

### Body IDs (`TeBodyId`) & DE441 Gotchas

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
| `TE_BODY_NUTATION` | `11` | `14` | — | Earth Nutations (Δψ, Δε) (`rad`, IAU 1980) |
| `TE_BODY_LIBRATION` | `12` | `15` | — | Lunar Librations (φ, θ, ψ) (`rad`, 3-1-3 PA) |
| `TE_BODY_EARTH_SSB` | `13` | `3` | `399` | Derived Earth center, SSB ICRF (needs EMB + Moon) |
| `TE_BODY_MOON_SSB` | `14` | `10` | `301` | Derived Moon center, SSB ICRF (needs EMB + Moon) |
| `TE_BODY_SSB` | `15` | `12` | `0` | Solar System Barycenter origin `(0, 0, 0)` |

Key gotchas to keep in mind:
- **EMB (`2`) vs. Earth (`13`) and Geocentric Moon (`9`) vs. Moon SSB (`14`):** Just like `DE441.eph`'s `ipt[]`, slot `2` is EMB and slot `9` is Geocentric Moon. Use `TE_BODY_EARTH_SSB` (`13`) or `TE_BODY_MOON_SSB` (`14`) (or `te_body_from_pleph()` / `te_body_from_naif()`) for SSB Earth/Moon states.
- **Outer planet barycenters vs. inner planet centers:** Matching DE441, bodies `4..8` are system barycenters while `0, 1, 3` are planet centers. `te_body_from_naif()` maps both `5..9` and `599..999` to the DE441 barycenter slot.
- **Variable per-body step sizes:** `TE441c.bin` uses body-major independent streams (`block_days` from `24 d` to `5,632 d`) rather than JPL's interleaved 32-day records. `te_open()` handles both identically.
- **No `TT-TDB` or mantle angular velocity series:** Standard `1,018`-double `DE441.eph` ends after `ipt[12]` (Lunar Librations) and omits optional `ipt[13..14]`. Use `te441_astro` (`te_astro_tt_to_tdb()` / `te_astro_tdb_to_tt()`) for analytical `TT ↔ TDB`.

---

## 2. Compiled Constants Library (`include/de441_constants.h`)

Exports all 645 DE441 Record 1 constants bit-for-bit (`0` ULP) with zero runtime file I/O:
- Convenience macros for primary constants (`DE441_CONST_AU`, `DE441_CONST_EMRAT`, `DE441_CONST_CLIGHT`, `DE441_CONST_GMS`, `DE441_CONST_GM1..GM9`, `DE441_CONST_RE`, `DE441_CONST_AM`, `DE441_CONST_J2E..J4E`, etc.).
- Lookup functions: `de441_const_count()`, `de441_const_at(index)`, and `de441_const_find(name, &value)`.

---

## 3. Astronomical Companion Library (`include/te441_astro.h`)

`te441_astro` provides pure-math, zero-maintenance utilities valid across TE441's full 30,000-year span. All angles are in **radians** (conversion macros `TE_ASTRO_DEG2RAD`, `TE_ASTRO_RAD2DEG`, `TE_ASTRO_ARCSEC2RAD`, `TE_ASTRO_RAD2ARCSEC`), distances in `km`, velocities in `km/s`, matrices row-major (`out = M * in`), and status codes reuse `TeStatus`.

> **Scope boundary:** UTC leap seconds, UT1/ΔT, polar motion, topocentric Alt/Az, and atmospheric refraction require live/empirical IERS or meteorological data and are deliberately left to **ERFA/SOFA** or **NOVAS**.

### Time & Calendar
- `te_astro_cal_to_jd(&dt, cal, &jd)` / `te_astro_jd_to_cal(jd, cal, &dt)` — Exact for positive and negative JDs across `[-3027215.5, 7930192.5]` using astronomical year numbering (`0 = 1 BC`). `TeAstroCalendar`: `TE_ASTRO_CAL_GREGORIAN`, `TE_ASTRO_CAL_JULIAN`, `TE_ASTRO_CAL_HISTORICAL` (Julian ≤ `1582-10-04`, Gregorian ≥ `1582-10-15`).
- `te_astro_jd_to_mjd(jd)` / `te_astro_mjd_to_jd(mjd)` — Modified Julian Date (`JD - 2400000.5`).
- `te_astro_tai_to_tt(jd_tai)` / `te_astro_tt_to_tai(jd_tt)` — Exact `±32.184 s`.
- `te_astro_tdb_minus_tt_sec(jd_tt)`, `te_astro_tt_to_tdb(jd_tt)`, `te_astro_tdb_to_tt(jd_tdb)` — Pure-periodic Fairhead & Bretagnon analytical series (`< 5 µs` near J2000, bounded across ±15,000 yr).

### Coordinate Frames, Precession, Nutation & Lunar PA/ME
- Matrix ops: `te_astro_mat3_mul_vec()`, `te_astro_mat3_tmul_vec()` (inverse orthogonal rotation), `te_astro_mat3_mul()`.
- Spherical: `te_astro_cart_to_sph(pos, vel, &sph)` / `te_astro_sph_to_cart(&sph, pos, vel)` (`vel` optional).
- Fixed J2000 frames: `te_astro_icrf_to_j2000_ecl_matrix(mat)`, `te_astro_icrf_to_galactic_matrix(mat)`.
- **Vondrák, Capitaine & Wallace (2011/2012) long-term precession (`±200,000 yr`, ICRS frame bias included):**
  - `te_astro_obliquity_mean(jed)`
  - `te_astro_precession_equ_matrix(jed, mat)` (`ICRF → Mean Equator & Equinox of Date`)
  - `te_astro_precession_ecl_matrix(jed, mat)` (`ICRF → Mean Ecliptic & Equinox of Date`)
- Nutation: `te_astro_nutation_matrix(dpsi, deps, eps_mean, mat)` and one-call `te_astro_icrf_to_true_equ_matrix(&eph, jed, mat)`.
- DE441 Lunar frames: `te_astro_libration_to_pa_matrix(libr_rad, mat)` (`ICRF → PA`), `te_astro_pa_to_me_matrix(mat)` (Park et al. 2021 `PA → ME`), `te_astro_selenographic_to_me()`, `te_astro_me_to_selenographic()`.

### Light-Time, Geocentric Sky Place & Geometry
- `te_astro_light_time(&eph, target, observer, jed, pos_km, &lt_sec)` — Iterative light-time for any target/observer pair.
- `te_astro_light_deflection()` — General-relativistic solar gravitational light deflection.
- `te_astro_aberration()` — Special-relativistic annual aberration.
- `te_astro_geocentric_place(&eph, target, jed, frame, &place)` — One-call astrometric (`TE_ASTRO_FRAME_ICRF`) or full geocentric apparent place (`TE_ASTRO_FRAME_MEAN_EQU`, `TE_ASTRO_FRAME_TRUE_EQU`, `TE_ASTRO_FRAME_MEAN_ECL`, `TE_ASTRO_FRAME_TRUE_ECL`).
- `te_astro_angular_sep(a, b, &sep_rad)` — Numerically stable `atan2(|a × b|, a · b)`.
- `te_astro_phase_geometry(target_from_obs_km, target_from_sun_km, &phase)` — Phase angle, solar elongation, and illuminated fraction.

### Osculating Keplerian Elements
- `te_astro_gm_from_au3day2(gm_au3day2, au_km)` — Converts DE441 `GMS`/`GM1..GM9` constants from `AU³/day²` to `km³/s²`.
- `te_astro_rv_to_kepler(pos_km, vel_kms, gm_km3s2, &kepler)` / `te_astro_kepler_to_rv(&kepler, gm_km3s2, pos_km, vel_kms)` — Handles elliptic, circular, equatorial, retrograde, parabolic ($e = 1$), and hyperbolic ($e > 1$) orbits cleanly via `q_km` (periapsis distance).

### Example: Geocentric Apparent Place of Mars (`te441_astro.h`)

```c
#include "te441_astro.h"
#include <stdio.h>

int main(void) {
    TeEph eph;
    if (te_open("data/TE441p.bin", TE_LOAD_AUTO, &eph) != TE_OK) {
        return 1;
    }

    TeAstroDateTime dt = { 2025, 1, 1, 0, 0, 0.0 }; /* 2025-01-01 00:00:00 TT */
    double jd_tt = 0.0;
    te_astro_cal_to_jd(&dt, TE_ASTRO_CAL_GREGORIAN, &jd_tt);
    double jed_tdb = te_astro_tt_to_tdb(jd_tt);

    TeAstroPlace mars;
    if (te_astro_geocentric_place(&eph, TE_BODY_MARS, jed_tdb,
                                  TE_ASTRO_FRAME_TRUE_EQU, &mars) == TE_OK) {
        printf("Mars apparent RA  : %.5f deg\n", mars.lon_rad * TE_ASTRO_RAD2DEG);
        printf("Mars apparent Dec : %.5f deg\n", mars.lat_rad * TE_ASTRO_RAD2DEG);
        printf("Light-time        : %.3f min\n", mars.lt_sec / 60.0);
    }

    te_close(&eph);
    return 0;
}
```
