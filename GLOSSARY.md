# TE441

TE441 is a universal ephemeris domain for representing, packing, and evaluating solar system trajectories, Earth nutations, and lunar physical librations derived from NASA/JPL DE441 over 30,000 years.

## Language

**Ephemeris Bundle**:
A single indexed container file (`TE441c.bin` or `TE441p.bin`) that holds all 13 **Body Slots** alongside the 645 **Dynamical Constants**.
_Avoid_: archive, package, combined file

**Standalone Payload**:
A self-contained binary ephemeris file for one **Body Slot**, identified by an 8-byte magic tag and readable independently or embedded inside an **Ephemeris Bundle**.
_Avoid_: single file, per-body binary, blob

**Body Slot**:
One of the 13 native ephemeris series (`0..12`) matching JPL DE441's `ipt[0..12]` table: eight planetary/barycentric trajectories, geocentric Moon, Sun, Earth nutations, and lunar physical librations.
_Avoid_: channel, track, series slot

**Equinoctial Elements**:
The non-singular orbital elements `(a, lambda, k, h, q, p)` defined in the J2000.0 mean ecliptic frame, used to represent planetary orbits cleanly at low eccentricity and inclination.
_Avoid_: Keplerian elements, orbital parameters

**Delaunay Arguments**:
The fundamental lunar and Earth-orientation angular arguments (`D, l, l', F, W1` or `l, l', F, D, Omega`) whose integer linear combinations form the phases of lunar, nutation, and libration Poisson terms.
_Avoid_: fundamental angles, phase arguments

**Sun Reflex**:
The Solar System Barycentric motion of the Sun embedded inside an inner-planet heliocentric **Standalone Payload** so barycentric state is recovered as heliocentric state plus **Sun Reflex**.
_Avoid_: solar offset, barycenter correction

**JPL Binary Ephemeris**:
An official NASA/JPL binary ephemeris file (such as `DE441.eph`) consisting of two header/constants records followed by fixed-length Chebyshev data records.
_Avoid_: DE file, raw ephemeris

**Dynamical Constant**:
One of the 645 named IEEE-754 double-precision physical constants (such as `AU`, `EMRAT`, and planetary `GM` values) defined in `DE441.eph` Records 0–1.
_Avoid_: parameter, header constant
