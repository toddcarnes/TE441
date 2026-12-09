# TE441 Release

Compact, standalone ISO C17 solar system ephemeris bundles (**`TE441c.bin`** & **`TE441p.bin`**), standalone per-body ephemerides, and prebuilt universal C17 reader SDKs covering **100% of NASA/JPL DE441** (`JED -3027215.5` to `7930192.5`, ~30,000 years, TDB, ICRF J2000.0): all 11 bodies, Earth Nutations, Lunar Physical Librations, and all 645 dynamical constants.

## Which Files Should I Download?

All ephemeris files are read by the exact same `te441` C17 API (`te_open()` auto-detects the format by magic header), so pick the combination that fits your use case:

| Your Use Case | What to Download | Why |
| :--- | :--- | :--- |
| **Planetarium, sky chart, mobile/WASM/web app, telescope GoTo, embedded/IoT, games, or historical astronomy** | **`TE441p.bin`** (`905.75 KB`) + an SDK bundle below | Entire 30,000-year solar system + nutations + lunar librations + 645 constants in **under 1 MB**, `< 1.0"` (`< 0.0003°`) RMS angular accuracy, zero disk I/O, exact analytical velocities. *(Already included inside every SDK bundle!)* |
| **Astrodynamics, trajectory design, eclipse/occultation timing, precision telescope pointing, or lunar-surface work** | **`TE441c.bin`** (`670.09 MB`) + an SDK bundle below | `< 1.0 km` Max 3D error on all 11 bodies, `< 0.40 mas` Max Earth Nutations, `< 7.69 mas` Max (~6.5 cm) Lunar Librations over 30,000 years — **~4.2× smaller** than `DE441.eph` with `< 15 KB` RAM streaming. |
| **Single-target / mission-specific app (e.g., only Mars + EMB + Sun, or only Moon + EMB)** | Pick individual **`.bin`** files below + an SDK bundle | Avoid downloading bodies you don't need (e.g., `mars.bin` is only `14.4 MB`, `moon_poisson.bin` is `80.2 KB`). |
| **Drop C17 source directly into an existing C/C++ project** | **`te441-*-src-sdk.zip`** | Minimal package with just `include/`, `src/`, `examples/demo.c`, `data/TE441p.bin`, and `CMakeLists.txt` — no generators or test clutter. |
| **Prebuilt static & shared libraries + CLI tools (`te441_demo`, `pack_te441`)** | **`te441-*-windows-x64.zip`**, **`linux-x64.tar.gz`**, or **`macos-arm64.tar.gz`** | Ready-to-link `te441` + `de441_constants` static and shared libraries (`.dll`/`.so`/`.dylib`), headers, `te441_demo` CLI, `TE441p.bin`, and docs. |
| **Reference auditing / meter-level comparison** | Official JPL **`DE441.eph`** (`~2.79 GB`, not hosted here) | Download `linux_m13000p17000.441` directly from [NASA/JPL SSD](https://ssd.jpl.nasa.gov/ftp/eph/planets/Linux/de441/) — `te441` opens it natively with identical code. |

---

## Release Assets Explained

### 1. SDK & Distribution Bundles
- **`te441-*-windows-x64.zip`** — Prebuilt MSVC x64 static (`te441.lib`, `de441_constants.lib`) and shared (`te441.dll` + `te441_shared.lib`, `de441_constants.dll` + `de441_constants_shared.lib`) libraries, headers (`include/`), CLI tools (`te441_demo.exe`, `pack_te441.exe`), `data/TE441p.bin`, `data/SHA256SUMS.txt`, and documentation.
- **`te441-*-linux-x64.tar.gz`** — Same prebuilt SDK bundle for Linux x64 (`libte441.a`, `libte441.so`, `libde441_constants.a`, `libde441_constants.so`, `te441_demo`, `pack_te441`).
- **`te441-*-macos-arm64.tar.gz`** — Same prebuilt SDK bundle for macOS Apple Silicon (`arm64`, static `.a` and shared `.dylib` libraries).
- **`te441-*-src-sdk.zip`** — Portable, minimal ISO C17 source distribution (`include/`, `src/`, `examples/demo.c`, `CMakeLists.txt`, `data/TE441p.bin`, docs).
- **`SDK_SHA256SUMS.txt`** — SHA-256 checksums for the 4 SDK archives above.

### 2. Combined Ephemeris Bundles (All 13 DE441 Series + All 645 Constants)
- **`TE441p.bin`** (`905.75 KB`) — Complete 30,000-year **Poisson** bundle (`< 1.0"` RMS angular error on every planet, Moon, nutations, and lunar librations). *(Also bundled inside `data/` in the Git repo and all SDK archives.)*
- **`TE441c.bin`** (`670.09 MB`) — Complete 30,000-year **Chebyshev** bundle (`< 1.0 km` Max on all 11 bodies, `< 0.40 mas` Max nutations, `< 7.69 mas` Max lunar librations).
- **`SHA256SUMS.txt`** — SHA-256 checksums for `TE441c.bin`, `TE441p.bin`, and all 26 standalone `.bin` files.

### 3. Standalone Per-Body Chebyshev Files (`< 1.0 km` Max / sub-mas)
Download only the bodies your application needs (all open directly in `te_open()`):
- **Inner Planets & Sun:** `mercury.bin` (`117.56 MB`), `venus.bin` (`24.12 MB`), `emb.bin` (`20.57 MB`), `mars.bin` (`14.37 MB`), `sun.bin` (`18.61 MB`)
- **Outer Planet Barycenters:** `jupiter.bin` (`4.65 MB`), `saturn.bin` (`2.33 MB`), `uranus.bin` (`1.16 MB`), `neptune.bin` (`903.3 KB`), `pluto.bin` (`821.0 KB`)
- **Moon & Earth/Moon Orientation:** `moon.bin` (`181.13 MB`, geocentric), `nutation.bin` (`111.46 MB`, `< 0.40 mas` Max), `libration.bin` (`172.42 MB`, `< 7.69 mas` Max)

### 4. Standalone Per-Body Poisson Files (`< 1.0"` RMS, analytical)
- **Inner Planets & Sun:** `mercury_poisson.bin` (`45.4 KB`), `venus_poisson.bin` (`63.2 KB`), `emb_poisson.bin` (`69.0 KB`), `mars_poisson.bin` (`82.7 KB`), `sun_poisson.bin` (`4.6 KB`)
- **Outer Planet Barycenters:** `jupiter_poisson.bin` (`103.4 KB`), `saturn_poisson.bin` (`119.4 KB`), `uranus_poisson.bin` (`112.8 KB`), `neptune_poisson.bin` (`29.2 KB`), `pluto_poisson.bin` (`112.2 KB`)
- **Moon & Earth/Moon Orientation:** `moon_poisson.bin` (`80.2 KB`, `0.716"` RMS), `nutation_poisson.bin` (`5.1 KB`, `0.0087"` RMS), `libration_poisson.bin` (`68.2 KB`, `0.728"` RMS)

> **Note:** Evaluating derived SSB Earth (`TE_BODY_EARTH_SSB`) or SSB Moon (`TE_BODY_MOON_SSB`) requires both `EMB` and `Moon`, so use `TE441c.bin` or `TE441p.bin` if you need SSB Earth/Moon states from a single file.

---

## Verifying Downloads

`SHA256SUMS.txt` uses paths relative to `data/` (e.g., `TE441c.bin`, `Chebyshev/mars.bin`, `Poisson/moon_poisson.bin`).

On Linux/macOS:

    # From your data/ directory (with standalone files in Chebyshev/ or Poisson/):
    sha256sum --ignore-missing -c SHA256SUMS.txt

    # For SDK bundles:
    sha256sum --ignore-missing -c SDK_SHA256SUMS.txt

On Windows (PowerShell):

    Get-FileHash .\TE441c.bin -Algorithm SHA256
    Select-String -Path .\SHA256SUMS.txt -Pattern 'TE441c\.bin'
