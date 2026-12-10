# TE441 Verified Accuracy & Compression Benchmarks

All benchmarks below were measured directly against NASA/JPL **`DE441.eph`** (`JED -3027215.5` to `7930192.5`, ~30,000 years) across **50,000 off-grid epochs** (including exact span endpoints `t_start` and `t_end`) using the compiled `te441` universal reader library (`TE441c.bin` in streaming mode and `TE441p.bin` in RAM mode).

## 1. Chebyshev Suite (`TE441c.bin` — 670.09 MB total vs. ~2.79 GB `DE441.eph`, ~4.2× smaller)

| Slot | Target & Frame | File (`Magic`) | Size | Segments (`block` × `nc`) | 3D Position RMS / Max | Angular RMS (deg / arcsec) | Angular Max (deg / arcsec) | Velocity / Rate RMS |
| :---: | :--- | :--- | ---: | :--- | :--- | :--- | :--- | ---: |
| `0` | **Mercury** (SSB) | `mercury.bin` (`MERCCHEB`) | `117.56 MB` | `171,210 × 64 d`, `nc=30` | `0.204 km` / `0.938 km` | `1.60e-7°` (`0.000575"`) | `1.13e-6°` (`0.004075"`) | `4.15e-6 km/s` |
| `1` | **Venus** (SSB) | `venus.bin` (`VENUCHEB`) | `24.12 MB` | `52,680 × 208 d`, `nc=20` | `0.057 km` / `0.417 km` | `2.14e-8°` (`0.000077"`) | `2.14e-7°` (`0.000771"`) | `1.99e-7 km/s` |
| `2` | **EMB** (SSB) | `emb.bin` (`EMB_CHEB`) | `20.57 MB` | `42,803 × 256 d`, `nc=21` | `0.122 km` / `0.858 km` | `3.17e-8°` (`0.000114"`) | `2.79e-7°` (`0.001004"`) | `3.69e-7 km/s` |
| `3` | **Mars** (SSB) | `mars.bin` (`MARSCHEB`) | `14.37 MB` | `28,535 × 384 d`, `nc=22` | `0.072 km` / `0.652 km` | `1.25e-8°` (`0.000045"`) | `1.23e-7°` (`0.000443"`) | `1.49e-7 km/s` |
| `4` | **Jupiter** (SSB bary) | `jupiter.bin` (`JUPTCHEB`) | `4.65 MB` | `10,701 × 1,024 d`, `nc=19` | `0.081 km` / `0.373 km` | `3.45e-9°` (`0.000012"`) | `1.95e-8°` (`0.000070"`) | `4.57e-8 km/s` |
| `5` | **Saturn** (SSB bary) | `saturn.bin` (`SATRCHEB`) | `2.33 MB` | `5,351 × 2,048 d`, `nc=19` | `0.048 km` / `0.369 km` | `1.17e-9°` (`0.000004"`) | `1.29e-8°` (`0.000046"`) | `1.65e-8 km/s` |
| `6` | **Uranus** (SSB bary) | `uranus.bin` (`URANCHEB`) | `1.16 MB` | `2,676 × 4,096 d`, `nc=19` | `0.155 km` / `0.840 km` | `1.95e-9°` (`0.000007"`) | `1.27e-8°` (`0.000046"`) | `2.91e-8 km/s` |
| `7` | **Neptune** (SSB bary) | `neptune.bin` (`NEPTCHEB`) | `903.3 KB` | `2,141 × 5,120 d`, `nc=18` | `0.157 km` / `0.825 km` | `1.23e-9°` (`0.000004"`) | `8.08e-9°` (`0.000029"`) | `2.18e-8 km/s` |
| `8` | **Pluto** (SSB bary) | `pluto.bin` (`PLUTCHEB`) | `821.0 KB` | `1,946 × 5,632 d`, `nc=18` | `0.111 km` / `0.815 km` | `8.33e-10°` (`0.000003"`) | `7.73e-9°` (`0.000028"`) | `1.43e-8 km/s` |
| `9` | **Moon** (Geocentric) | `moon.bin` (`MOONCHEB`) | `181.13 MB` | `304,373 × 36 d`, `nc=26` | `0.139 km` / `0.759 km` | `1.48e-5°` (`0.053301"`) | `1.16e-4°` (`0.417032"`) | `4.04e-6 km/s` |
| `10` | **Sun** (SSB) | `sun.bin` (`SUN_CHEB`) | `18.61 MB` | `42,803 × 256 d`, `nc=19` | `0.325 km` / `0.830 km` | `1.24e-7°` (`0.00045"`) at 1 AU\* | `3.18e-7°` (`0.00114"`) at 1 AU\* | `8.93e-7 km/s` |
| `11` | **Earth Nutations** | `nutation.bin` (`NUT_CHEB`) | `111.46 MB` | `456,559 × 24 d`, `nc=16` | *(angles: Δψ, Δε)* | `2.02e-8°` (`0.0728 mas`) | `1.11e-7°` (`0.3989 mas`) | `2.05e-9 "/s` |
| `12` | **Lunar Librations** | `libration.bin` (`LIBRCHEB`) | `172.42 MB` | `342,419 × 32 d`, `nc=22` | *(~`0.9 cm` / `6.5 cm` lunar surface)* | `3.05e-7°` (`1.097 mas`) | `2.14e-6°` (`7.692 mas`) | `3.14e-8 "/s` |

## 2. Poisson Suite (`TE441p.bin` — 905.75 KB total vs. ~2.79 GB `DE441.eph`, ~3,100× smaller)

| Slot | Target & Frame | File (`Magic`) | Size | Analytical Model | 3D Position RMS / Max | Angular RMS (deg / arcsec) | Angular Max (deg / arcsec) | Velocity / Rate RMS |
| :---: | :--- | :--- | ---: | :--- | :--- | :--- | :--- | ---: |
| `0` | **Mercury** (SSB) | `mercury_poisson.bin` (`MERCPOIS`) | `45.4 KB` | Helio equin `deg=8` (`125`f) + Sun reflex (`183`f) | `93.7 km` / `386.6 km` | `7.50e-5°` (`0.270"`) | `4.57e-4°` (`1.645"`) | `7.49e-5 km/s` |
| `1` | **Venus** (SSB) | `venus_poisson.bin` (`VENUPOIS`) | `63.2 KB` | Helio equin `deg=6` (`222`f) + Sun reflex (`161`f) | `201.8 km` / `696.8 km` | `9.24e-5°` (`0.333"`) | `3.67e-4°` (`1.320"`) | `1.55e-4 km/s` |
| `2` | **EMB** (SSB) | `emb_poisson.bin` (`EMB_POIS`) | `69.0 KB` | Helio equin `deg=6` (`254`f) + Sun reflex (`161`f) | `210.3 km` / `748.4 km` | `6.98e-5°` (`0.251"`) | `2.91e-4°` (`1.047"`) | `1.49e-4 km/s` |
| `3` | **Mars** (SSB) | `mars_poisson.bin` (`MARSPOIS`) | `82.7 KB` | Helio equin `deg=6` (`308`f) + Sun reflex (`158`f) | `318.8 km` / `1,459.0 km` | `7.20e-5°` (`0.259"`) | `4.09e-4°` (`1.471"`) | `1.15e-4 km/s` |
| `4` | **Jupiter** (SSB bary) | `jupiter_poisson.bin` (`JUPTPOIS`) | `103.4 KB` | SSB equin `deg=6` (`484`f / `2,043` cols) | `2,088.0 km` / `13,441.0 km` | `1.37e-4°` (`0.495"`) | `1.00e-3°` (`3.607"`) | `1.06e-4 km/s` |
| `5` | **Saturn** (SSB bary) | `saturn_poisson.bin` (`SATRPOIS`) | `119.4 KB` | SSB equin `deg=6` (`556`f / `2,361` cols) | `7,050.7 km` / `43,451.8 km` | `2.57e-4°` (`0.925"`) | `1.72e-3°` (`6.188"`) | `3.09e-4 km/s` |
| `6` | **Uranus** (SSB bary) | `uranus_poisson.bin` (`URANPOIS`) | `112.8 KB` | SSB equin `deg=5` (`544`f / `2,224` cols) | `4,797.0 km` / `25,706.0 km` | `8.55e-5°` (`0.308"`) | `5.36e-4°` (`1.931"`) | `8.13e-5 km/s` |
| `7` | **Neptune** (SSB bary) | `neptune_poisson.bin` (`NEPTPOIS`) | `29.2 KB` | SSB equin `deg=5` (`143`f / `574` cols) | `13,474.3 km` / `52,336.1 km` | `1.60e-4°` (`0.576"`) | `6.71e-4°` (`2.417"`) | `1.15e-4 km/s` |
| `8` | **Pluto** (SSB bary) | `pluto_poisson.bin` (`PLUTPOIS`) | `112.2 KB` | SSB equin `deg=5` (`538`f / `2,212` cols) | `18,939.7 km` / `82,364.8 km` | `1.73e-4°` (`0.621"`) | `9.61e-4°` (`3.460"`) | `3.02e-4 km/s` |
| `9` | **Moon** (Geocentric) | `moon_poisson.bin` (`MOONPOIS`) | `80.2 KB` | Ecliptic-of-date Delaunay `arg_deg=12` (`718` terms) | `1.374 km` / `11.515 km` | `1.99e-4°` (`0.716"`) | `1.82e-3°` (`6.545"`) | `4.84e-6 km/s` |
| `10` | **Sun** (SSB) | `sun_poisson.bin` (`SUN_POIS`) | `4.6 KB` | 3-axis Cartesian harmonics (`64` terms/axis) | `853.5 km` / `5,190.5 km` | `3.27e-4°` (`1.18"`) at 1 AU\* | `1.99e-3°` (`7.16"`) at 1 AU\* | `2.01e-5 km/s` |
| `11` | **Earth Nutations** | `nutation_poisson.bin` (`NUT_POIS`) | `5.1 KB` | IAU 1980 Delaunay `arg_deg=3` (`67` terms) | *(angles: Δψ, Δε)* | `2.42e-6°` (`0.0087"`) | `7.61e-6°` (`0.0274"`) | `7.19e-9 "/s` |
| `12` | **Lunar Librations** | `libration_poisson.bin` (`LIBRPOIS`) | `68.2 KB` | Delaunay + Chandler wobble `arg_deg=12` (`379` terms) | *(~`6.1 m` / `32 m` lunar surface)* | `2.02e-4°` (`0.7279"`) | `1.06e-3°` (`3.8332"`) | `2.02e-6 "/s` |

*\*Note on Sun angular error: Because the Sun orbits inside ~0.01 AU of the SSB origin (occasionally passing within ~50,000 km of the SSB), barycentric direction angles relative to the SSB origin are not physical sky angles. The angular figures shown for the Sun are its equivalent apparent sky error as viewed from Earth at 1 AU (`dr / 1 AU`).*

## 3. Constants & Bundle Parity

- **Constants:** All **645** DE441 dynamical constants (`AU`, `EMRAT`, `CLIGHT`, `GMS`, `GM1..GM9`, Earth/Moon gravity harmonics, and 343 perturbing asteroid masses `MA####`) match `DE441.eph` Record 1 **bit-for-bit (`0` ULP)** in `TE441c.bin`, `TE441p.bin`, and `de441_constants`.
- **Standalone vs. Bundle Parity:** All 26 standalone `.bin` files produce **bit-for-bit identical (`0` ULP)** outputs to their corresponding slots inside `TE441c.bin` (both `TE_LOAD_STREAM` and `TE_LOAD_MEMORY`) and `TE441p.bin`.

## 4. `te441_astro` Verification Against NASA/JPL Horizons

The optional companion library (`include/te441_astro.h`, CMake target `te441::te441_astro`) is verified in `tests/test_te441_astro.c` against **23 official NASA/JPL Horizons geocentric observer rows** (`CENTER='500@399'`, `TIME_TYPE='TT'`) covering Sun, Moon, Mars, Jupiter barycenter, and Saturn barycenter across `3000 BC`, `1600`, `2000`, `2025`, and `2200`:

| Ephemeris | Size | Max ICRF Residual (1600–2200) | Max Apparent Equ (1600–2200) | Max True Ecliptic (1600–2200) |
| :--- | ---: | ---: | ---: | ---: |
| **`DE441.eph`** | `~2.79 GB` | **`0.022"`** | **`1.049"`** | **`1.034"`** |
| **`TE441c.bin`** | `670.09 MB` | **`0.190"`** | **`1.049"`** | **`1.034"`** |
| **`TE441p.bin`** | `905.75 KB` | **`1.941"`** | **`1.702"`** | **`1.714"`** |

Notes on interpreting these residuals:
- **ICRF (`TE_ASTRO_FRAME_ICRF`):** Tests `te_astro_tt_to_tdb()` + ephemeris position + iterative light-time correction (no precession or nutation). On `DE441.eph`, `0.022"` is at the `0.00001°` (`0.036"`) printout rounding limit of Horizons. On `TE441c.bin`, the `0.190"` maximum comes from the Moon (at ~384,000 km, `< 0.76 km` Chebyshev tolerance is `~0.19"` on the sky); all planets are sub-milliarcsecond.
- **Apparent Equator & True Ecliptic (`TE_ASTRO_FRAME_TRUE_EQU`, `TE_ASTRO_FRAME_TRUE_ECL`):** Tests the full pipeline stacked together (`TT → TDB` + light-time + solar gravitational light deflection + annual aberration + Vondrák 2011 long-term precession + DE441 nutation). `TE441c.bin` is indistinguishable from `DE441.eph` (`1.049"` / `1.034"`). The `~1.05"` floor versus Horizons across 1600–2200 is an expected model difference: Horizons uses IAU 1976 / IAU 2000A precession-nutation, whereas `te441_astro` pairs Vondrák et al. (2011/2012) long-term precession (`±200,000 yr`) with DE441's built-in IAU 1980 nutation (`TE_BODY_NUTATION`).
- **One-way light-time & phase/elongation:** All 23 rows also match Horizons light-time to `< 0.02 s` (`DE441.eph` / `TE441c.bin`) or `< 0.5 s` (`TE441p.bin`), and solar elongation (`S-O-T`) / phase angle (`S-T-O`) to `< 0.02°`.
