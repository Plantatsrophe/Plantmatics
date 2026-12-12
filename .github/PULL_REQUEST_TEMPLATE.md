## Summary
Briefly describe the changes and the biological or engineering motivation behind this pull request.

## Checklist
- [ ] Every modified `.py`, `.R`, `.ts`, `.tsx`, `.css`, `.rs`, and `.sh` file stays strictly under `500` lines.
- [ ] All `.R` changes use pure POSIX ERE (zero Perl escapes) and pass `synchronous = NULL` on every `RSQLite::SQLite()` connection.
- [ ] Verified `.venv/bin/python tests/run_audit.py --fast` passes (`100%`).
- [ ] Verified full `.venv/bin/python tests/run_audit.py --skip-figures` passes when touching R stages or SQLite contracts.
- [ ] Verified `cd gui && npm run build && npx playwright test` passes when touching `gui/` or `plantmatics/gui_backend/`.
- [ ] Confirmed zero sensitive conservation coordinates, private API keys, or local `.sqlite` databases are staged.
