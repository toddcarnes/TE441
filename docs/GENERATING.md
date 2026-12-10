# Regenerating TE441 Binaries from Official JPL `DE441.eph`

All prebuilt binaries (`TE441c.bin` and the 26 standalone per-body `.bin` files) are attached to every **GitHub Release**, and `data/TE441p.bin` is tracked directly in this repository. Follow the steps below if you want to rebuild any `.bin` file or combined bundle locally from NASA/JPL's official `DE441.eph`.

## 1. Obtain Official JPL `DE441.eph`

Download `linux_m13000p17000.441` (`~2.79 GB`) from NASA/JPL Solar System Dynamics:
- https://ssd.jpl.nasa.gov/ftp/eph/planets/Linux/de441/

Place it in the repository root and rename it to `DE441.eph`.

## 2. Build the Generator & Packer Tools

Configure and build with `-DTE441_BUILD_GENERATORS=ON` (this also enables `pack_te441` and OpenMP parallelism where available):

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DTE441_BUILD_GENERATORS=ON
cmake --build build --config Release
```

*(On Windows MSVC, compiled executables live under `.\build\Release\`.)*

## 3. Generate Per-Body Payloads

Run any generator from the repository root. Outputs are written to `data/Chebyshev/` or `data/Poisson/` automatically (optional CLI args: `[de441.eph] [out_path]`):

```bash
# Chebyshev payloads (all 13 series, or a single body name such as `mars`)
./build/build_te441_cheb all

# Poisson payloads
./build/build_inner_poisson all      # Mercury, Venus, EMB, Mars
./build/build_outer_poisson all      # Jupiter, Saturn, Uranus, Neptune, Pluto
./build/gen_sun_poisson              # Sun (SSB)
./build/build_moon_poisson           # Moon (Geocentric)
./build/build_nutation_poisson       # Earth Nutations
./build/build_libration_poisson      # Lunar Librations (must run AFTER build_moon_poisson)
```

> **Note:** `build_libration_poisson` reuses the degree-12 Delaunay argument polynomials from `data/Poisson/moon_poisson.bin`, so always run `build_moon_poisson` before `build_libration_poisson`.

## 4. Pack Combined Bundles & Verify

Once all 13 Chebyshev or 13 Poisson `.bin` files exist, pack `data/TE441c.bin` and `data/TE441p.bin`:

```bash
./build/pack_te441 DE441.eph data
```

Run the CTest suite to verify all generated files against `DE441.eph` across 5,000 epochs and all 645 dynamical constants:

```bash
ctest --test-dir build -C Release --output-on-failure
```
