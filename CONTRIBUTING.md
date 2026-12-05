# Contributing to TE441

Contributions, bug reports, and accuracy improvements are welcome!

## Design Principles

- **Pure ISO C17 (`-std=c17`), Zero External Dependencies:** The core `te441` and `de441_constants` libraries depend only on the C17 standard library and `<math.h>`.
- **Direct Verification Against JPL `DE441.eph`:** Any changes to evaluators, binary formats, or generators must be verified directly against NASA/JPL's official `DE441.eph` across the full 30,000-year span (`JED -3027215.5` to `7930192.5`).
- **Warning-Free Builds:** All code must compile cleanly with `-DTE441_WARNINGS_AS_ERRORS=ON` across GCC, Clang, and MSVC (`-Wall -Wextra -Wpedantic -Werror` / `/W4 /WX`).
- **Keep the Repository Lightweight:** Do not commit `DE441.eph`, `data/TE441c.bin`, or standalone per-body `.bin` files. Only `data/TE441p.bin` and `data/SHA256SUMS.txt` are tracked in Git.

## Building & Testing Locally

    cmake -B build -DCMAKE_BUILD_TYPE=Release -DTE441_BUILD_TOOLS=ON -DTE441_WARNINGS_AS_ERRORS=ON
    cmake --build build --config Release
    ctest --test-dir build -C Release --output-on-failure

To also compile all 27 DE441 generators:

    cmake -B build -DCMAKE_BUILD_TYPE=Release -DTE441_BUILD_GENERATORS=ON -DTE441_WARNINGS_AS_ERRORS=ON
    cmake --build build --config Release

If you have JPL's `DE441.eph` in the repository root and `data/TE441c.bin` in `data/`, `ctest` automatically runs the extended 5,000-epoch direct-`DE441.eph` verification across all 15 targets and all 645 constants.

## Submitting Pull Requests

1. Fork the repository and create a topic branch from `main`.
2. Ensure all new `.c`/`.h` source files include the project's MIT license header.
3. Run `ctest` with `-DTE441_WARNINGS_AS_ERRORS=ON` and verify CI passes on Linux, macOS, and Windows.
4. Clearly describe what changed and, for numerical changes, include before/after RMS and Max errors verified against `DE441.eph`.
