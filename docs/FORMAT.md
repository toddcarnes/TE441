# TE441 Binary File Formats

All multi-byte values in `TE441c.bin`, `TE441p.bin`, and standalone per-body `.bin` files are little-endian IEEE-754 `double` (64-bit) and fixed-width integers (`uint32_t`, `uint64_t`, `int8_t`, `uint8_t`, `uint16_t`), 8-byte aligned.

## 1. Combined Container Format (`TE441c.bin` & `TE441p.bin`)

The combined bundle is a **body-major indexed container** that embeds each series' exact standalone `.bin` payload verbatim on an 8-byte boundary alongside the 645 exact DE441 dynamical constants:

1. **Container Header (`64` bytes):**
   - `char magic[8]`: `"TE441C\0\0"` (Chebyshev bundle) or `"TE441P\0\0"` (Poisson bundle)
   - `uint32_t version`: `1`
   - `uint32_t flags`: bit `0` = embedded constants table present (`1`)
   - `uint32_t n_entries`: number of TOC entries (`13` for full DE441)
   - `uint32_t n_constants`: number of embedded constants (`645`)
   - `uint64_t const_offset`: byte offset from start of file to `TeConstEntry[n_constants]`
   - `double t_start`, `double t_end`: valid span JED (TDB)
   - `double au_km`, `double emrat`: core DE441 constants
2. **Table of Contents (`n_entries * 32` bytes, at byte `64`):**
   - `uint32_t body_id`: `0..12` matching `DE441.eph` `ipt[0..12]`
   - `uint32_t format_kind`: payload decoder tag (`1..8`)
   - `char payload_magic[8]`: exact 8-byte magic of the embedded payload
   - `uint64_t byte_offset`: 8-byte-aligned byte offset from start of file
   - `uint64_t byte_size`: exact byte length of the embedded payload
3. **Embedded Constants Table (`n_constants * 16` bytes, at `const_offset`):**
   - Array of `{ char name[8]; double value; }` copied bit-for-bit from `DE441.eph` Records 0–1.
4. **Embedded Payloads (8-byte aligned):**
   - Verbatim copies of the 13 standalone Chebyshev or Poisson payloads.

## 2. Standalone Payload Formats (Auto-Detected by 8-Byte Magic)

### A. Segmented Chebyshev (`48`-byte header)
- **Magics:** `"MERCCHEB"`, `"VENUCHEB"`, `"EMB_CHEB"`, `"MARSCHEB"`, `"JUPTCHEB"`, `"SATRCHEB"`, `"URANCHEB"`, `"NEPTCHEB"`, `"PLUTCHEB"`, `"MOONCHEB"`, `"SUNCHEB\0"`, `"NUT_CHEB"` (2 components), `"LIBRCHEB"`.
- **Header (`48` bytes):** `magic[8]`, `version` (`1`), `n_blocks`, `n_coeff`, `reserved` (`0`), `t_start`, `t_end`, `block_days`.
- **Payload:** Flat row-major `double[n_blocks][n_comp][n_coeff]` (`n_comp = 2` for Nutation, `3` for all others). Each block spans `[t0, min(t0 + block_days, t_end)]` mapped to `x in [-1, 1]`. Analytical derivative scaled by `2.0 / ((t1 - t0) * 86400.0)` gives `km/s` or `rad/s`.

### B. Outer-Planet Equinoctial Poisson (`56`-byte header)
- **Magics:** `"JUPTPOIS"`, `"SATRPOIS"`, `"URANPOIS"`, `"NEPTPOIS"`, `"PLUTPOIS"`.
- **Header (`56` bytes):** `magic[8]`, `version` (`1`), `poly_deg`, `n_freqs`, `n_cols`, `t_start`, `t_end`, `t_mid`, `t_half_yr`.
- **Payload:** `EquinPoisFreq[n_freqs]` (`{ double freq_cy_yr; uint32_t deg; uint32_t reserved; }`) + `double[6][n_cols]` for SSB J2000.0 mean-ecliptic equinoctial elements `(a [AU], lambda [deg], k, h, q, p)`, converted analytically to ICRF `(X, Y, Z)` and `(Vx, Vy, Vz)`.

### C. Inner-Planet Heliocentric Equinoctial + Sun SSB Reflex Poisson (`72`-byte header)
- **Magics:** `"MERCPOIS"`, `"VENUPOIS"`, `"EMB_POIS"`, `"MARSPOIS"`.
- **Header (`72` bytes):** `magic[8]`, `version` (`1`), `poly_deg`, `n_freqs`, `n_cols`, `sun_poly_deg`, `n_sun_freqs`, `n_sun_cols`, `reserved` (`0`), `t_start`, `t_end`, `t_mid`, `t_half_yr`.
- **Payload:** Planet heliocentric equinoctial table (`EquinPoisFreq[n_freqs]` + `double[6][n_cols]`) followed by embedded Sun SSB ICRF Cartesian table (`EquinPoisFreq[n_sun_freqs]` + `double[3][n_sun_cols]`). State is `r_SSB = r_helio + r_Sun_SSB`.

### D. Sun SSB Harmonic Poisson (`56`-byte header)
- **Magic:** `"SUNPOISN"`.
- **Header (`56` bytes):** `magic[8]`, `version` (`1`), `n_terms`, `reserved`, `reserved2`, `t_start`, `t_end`, `t_ref`, `time_scale` (`86400.0`).
- **Payload:** For each axis `X, Y, Z`: `{ c0, c1 }`, `omega[n_terms]`, `cos_coeff[n_terms]`, `sin_coeff[n_terms]`.

### E. Geocentric Moon Ecliptic-of-Date Delaunay Poisson (`64`-byte header)
- **Magic:** `"MOONPOIS"`.
- **Header (`64` bytes):** `magic[8]`, `version` (`1`), `arg_poly_deg` (`12`), `poly_deg` (`6`), `n_terms`, `n_cols`, `reserved` (`0`), `t_start`, `t_end`, `t_mid`, `t_half_yr`.
- **Payload:** `double[7][arg_poly_deg + 1]` for `(D, l, l', F, W1, q_E, p_E)`, `MoonLibrTerm[n_terms]` (`16` B each: `iD, il, ilp, iF, iW, deg, reserved, extra_freq_cy_yr`), and `double[3][n_cols]` for spherical `(d_lon, lat, r)` in the instantaneous mean ecliptic of date, rotated via `(q_E, p_E)` and IAU 2006 obliquity to Geocentric ICRF with exact analytical velocity.

### F. Earth Nutation Delaunay Poisson (`64`-byte header)
- **Magic:** `"NUT_POIS"`.
- **Header (`64` bytes):** Same layout as `MOONPOIS` (`arg_poly_deg = 3`, `poly_deg = 4`).
- **Payload:** `double[5][4]` for cubic IAU 1980 Delaunay arguments `(l, l', F, D, Omega)`, `NutPoisTerm[n_terms]` (`8` B each: `il, ilp, iF, iD, iOm, deg, reserved`), and `double[2][n_cols]` for `(dpsi, deps)` in radians.

### G. Lunar Physical Libration Poisson (`64`-byte header)
- **Magic:** `"LIBRPOIS"`.
- **Header (`64` bytes):** Same layout as `MOONPOIS` (`arg_poly_deg = 12`, `poly_deg = 6`).
- **Payload:** `double[6][13]` for `(D, l, l', F, W1, psi_mean)`, `MoonLibrTerm[n_terms]` (`16` B each), and `double[3][n_cols]` for 3-1-3 Euler angles `(phi, theta, psi - psi_mean)` in radians.

## 3. Official JPL DE Binary Compatibility (`DE441.eph`)

When opening a file whose magic does not match any native format, `te_open()` checks for the official JPL binary header (`"JPL Planetary Ephemeris DE..."`), deduces the exact record length in doubles (`1018` for `DE441.eph`) from `ipt[0..11]` and `lpt`, loads all `ncon` constants from Records 0–1, and evaluates all 13 slots via a single cached record buffer.
