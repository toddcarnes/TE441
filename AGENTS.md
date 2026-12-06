# AGENTS.md

## Agent skills

### Issue tracker

Issues are tracked in GitHub Issues for `toddcarnes/TE441` via `gh`. See `docs/agents/issue-tracker.md`.

### Triage labels

Default five-role vocabulary (`needs-triage`, `needs-info`, `ready-for-agent`, `ready-for-human`, `wontfix`). See `docs/agents/triage-labels.md`.

### Domain docs

Single-context (`GLOSSARY.md` + `docs/adr/` at the repo root). See `docs/agents/domain.md`.

## Git workflow

### Merging branches

Always merge branches into `main` using a merge commit (`git merge --no-ff`) so that full branch history is preserved. Do not fast-forward or squash-merge into `main`.
