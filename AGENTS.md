# AGENTS.md

## Agent skills

### Issue tracker

Issues are tracked in GitHub Issues for `toddcarnes/TE441` via `gh`. See `docs/agents/issue-tracker.md`.

### Triage labels

Default five-role vocabulary (`needs-triage`, `needs-info`, `ready-for-agent`, `ready-for-human`, `wontfix`). See `docs/agents/triage-labels.md`.

### Domain docs

Single-context (`GLOSSARY.md` + `docs/adr/` at the repo root). See `docs/agents/domain.md`.

### Grilling

Always ask grilling questions **one at a time**, waiting for the user's answer before asking the next question.

## Git workflow

### Merging branches

Always merge branches into `main` using a merge commit (`git merge --no-ff`) so that full branch history is preserved. Do not fast-forward or squash-merge into `main`.

### Draft releases

When creating or updating a draft GitHub Release (e.g. `v1.x.y`):

1. **Recent changes section:** The release page must include a section at the bottom listing all recent changes since the previous release (`.github/workflows/release.yml` assembles this automatically from the matching `## [x.y.z]` section in `CHANGELOG.md` plus a compare link).
2. **All ephemeris assets uploaded:** CI only builds and attaches the 5 SDK assets (`te441-*-linux-x64.tar.gz`, `te441-*-macos-arm64.tar.gz`, `te441-*-windows-x64.zip`, `te441-*-src-sdk.zip`, `SDK_SHA256SUMS.txt`). Always upload all 29 local ephemeris assets (`data/TE441c.bin`, `data/TE441p.bin`, `data/SHA256SUMS.txt`, all 13 `data/Chebyshev/*.bin`, and all 13 `data/Poisson/*.bin`) to the draft release via `gh release upload <tag> ... --clobber` so the draft contains the full set of 34 uploaded assets (36 including GitHub's auto-generated source archives).
