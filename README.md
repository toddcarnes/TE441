# TE441

[![CI](https://github.com/toddcarnes/TE441/actions/workflows/ci.yml/badge.svg)](https://github.com/toddcarnes/TE441/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/toddcarnes/TE441)](https://github.com/toddcarnes/TE441/releases)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Compact, standalone ISO C17 solar system ephemeris bundles (**`TE441c.bin`** & **`TE441p.bin`**) and a zero-dependency C17 library suite covering **100% of JPL DE441** across its full ~30,000-year span (`JED -3027215.5` to `7930192.5`, TDB, ICRF J2000.0): all 11 celestial bodies, Earth Nutations, Lunar Physical Librations, and all 645 dynamical constants.

## At a Glance

All ephemeris formats share the exact same C17 API (`include/te441.h`), so you can prototype with the 906 KB `TE441p.bin` and switch to `TE441c.bin` or official `DE441.eph` by changing a single filename:

| Component / Tier | Size | Accuracy vs. `DE441.eph` (30,000 yr) | Best For |
| :--- | ---: | :--- | :--- |
| **`TE441p.bin`** *(Poisson bundle, in `data/`)* | `905.75 KB` | `< 1.0"` RMS planets/Moon; `0.0087"` nut; `0.73"` libr | Planetariums, mobile/WASM/embedded, GoTo, historical sky apps, CI |
| **`TE441c.bin`** *(Chebyshev bundle, Releases)* | `670.09 MB` | `< 1.0 km` Max 3D; `< 0.40 mas` nut; `< 7.69 mas` libr | Astrodynamics, eclipse/occultation timing, selenography (`< 7 cm`), VLBI |
| **Standalone Per-Body `.bin`** *(Releases)* | `4.6 KB` – `181 MB` | Bit-for-bit identical to bundle slots (`0` ULP) | Single-target tools (e.g., Mars transfers or lunar almanacs) |
| **`DE441.eph`** *(official JPL, external)* | `~2.79 GB` | Reference | Auditing, side-by-side verification, meter-level work |
| **`de441_constants`** *(C17 library, no file)* | Compiled | All 645 DE441 Record 1 constants (`0` ULP) | N-body integrators needing `AU`, `EMRAT`, `CLIGHT`, `GMS`, `GM1..9` |
| **`te441_astro`** *(optional C17 companion)* | Compiled | Verified vs. NASA/JPL Horizons (`3000 BC` – `2200`) | Calendar↔JD (negative JDs), `TT↔TDB`, Vondrák 2011 precession, apparent RA/Dec, Lunar PA/ME, Keplerian elements |

See [docs/BENCHMARKS.md](docs/BENCHMARKS.md) for the complete 50,000-epoch per-body accuracy tables and NASA/JPL Horizons verification results.

## Getting the Data Files

| File(s) | Size | Where to Get It | Tracked in Git? |
| :--- | ---: | :--- | :---: |
| **`data/TE441p.bin`** | `905.75 KB` | Included in this repository (`data/`) so clones and CI work out of the box | **Yes** |
| **`data/SHA256SUMS.txt`** | `2.5 KB` | Included in this repository (`data/`) for verifying all 28 `.bin` files | **Yes** |
| **`data/TE441c.bin`** & 26 standalone `.bin` | `670.09 MB` | Download from [GitHub Releases](https://github.com/toddcarnes/TE441/releases), or rebuild via [docs/GENERATING.md](docs/GENERATING.md) | **No** |
| **`DE441.eph`** *(optional reference)* | `~2.79 GB` | Download `linux_m13000p17000.441` from [NASA/JPL SSD](https://ssd.jpl.nasa.gov/ftp/eph/planets/Linux/de441/) and rename to `DE441.eph` | **No** |

## Building & Testing

Pure ISO C17 (`-std=c17`), requiring only `<math.h>`. Builds and tests out of the box using the included `data/TE441p.bin`:

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
```

Add `-DTE441_BUILD_SHARED=ON` to also build shared libraries (`te441::te441_shared`, `te441::de441_constants_shared`, `te441::te441_astro_shared`). Run the included CLI inspector or compare any two ephemeris files at any JED:

```bash
./build/te441_demo data/TE441p.bin
./build/te441_demo data/TE441c.bin DE441.eph 2451545.0
```

*(On Windows MSVC, executables live under `.\build\Release\`. When `DE441.eph` and/or `data/TE441c.bin` are present locally, `ctest` automatically runs extended verification against them.)*

## Quick Start (C17)

```c
#include "te441.h"
#include <stdio.h>

int main(void) {
    TeEph eph;
    /* Works identically on TE441p.bin, TE441c.bin, DE441.eph, or any standalone .bin */
    int rc = te_open("data/TE441p.bin", TE_LOAD_AUTO, &eph);
    if (rc != TE_OK) {
        fprintf(stderr, "Failed to open ephemeris: %s\n", te_status_name(rc));
        return 1;
    }

    double pos_km[3], vel_kms[3];
    /* Geocentric Mars at J2000.0 (pass NULL for vel_kms if only position is needed) */
    rc = te_eval_relative(&eph, TE_BODY_MARS, TE_BODY_EARTH_SSB, 2451545.0, pos_km, vel_kms);
    if (rc == TE_OK) {
        printf("Mars (geo) pos: %.3f, %.3f, %.3f km\n", pos_km[0], pos_km[1], pos_km[2]);
        printf("Mars (geo) vel: %.6f, %.6f, %.6f km/s\n", vel_kms[0], vel_kms[1], vel_kms[2]);
    }

    te_close(&eph);
    return (rc == TE_OK) ? 0 : 1;
}
```

For calendar/TDB time conversions, Vondrák 2011 long-term precession, geocentric apparent RA/Dec, lunar PA/ME frames, and osculating Keplerian elements, link `te441::te441_astro` and `#include "te441_astro.h"` — see [docs/API.md](docs/API.md) for examples.

## Documentation

- **[API Reference & Usage Guide](docs/API.md)** — `te441.h`, `de441_constants.h`, `te441_astro.h`, `TeBodyId` / PLEPH / NAIF mapping, thread safety, and DE441 gotchas.
- **[Accuracy & Horizons Benchmarks](docs/BENCHMARKS.md)** — Complete 50,000-epoch Chebyshev & Poisson tables and NASA/JPL Horizons verification results.
- **[Binary Format Specification](docs/FORMAT.md)** — On-disk container, TOC, constants table, and payload wire formats.
- **[Regenerating from `DE441.eph`](docs/GENERATING.md)** — Rebuilding `TE441c.bin`, `TE441p.bin`, and standalone `.bin` payloads locally from JPL's reference file.
- **[Changelog](CHANGELOG.md)** & **[Contributing](CONTRIBUTING.md)** — Release history and contribution guidelines.

## License

MIT License — see [LICENSE](LICENSE). Ephemeris data is derived from NASA/JPL DE441 (public domain / JPL Solar System Dynamics).
