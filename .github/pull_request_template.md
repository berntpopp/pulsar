## Summary

- What changed and why?

## Output-Change Contract

- [ ] Byte-identical to `main` (`fixtures/golden/manifest.tsv` unchanged), **or**
- [ ] `(OUTPUT-CHANGING)` in PR title, `fixtures/golden/manifest.tsv` refreshed, and dated entry added to `docs/intended-divergences.md`.

## Verification Checklist

- [ ] Clean-room rule followed (no GPL/LGPL code copied or translated)
- [ ] `./scripts/check.sh full` passes
- [ ] `./scripts/golden_gate.sh` passes (`1T == 4T`)
- [ ] `docs/` updated if CLI flags, outputs, or known limits changed
