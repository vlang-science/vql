## Linked Issue
<!--
Required by Danger.js: a closing/reference keyword followed by the issue, on its own line.
Accepted: Closes|Fixes|Resolves|Refs|Part of + #123, owner/repo#123, or a full issue URL.
A bare #123 or a PR number in the title does not count. Text in HTML comments is ignored.
-->
Closes #

## Summary
<!-- Describe what this PR changes and why; reference ROADMAP.md / Project #4 context. -->

## Architecture & Module Placement
- [ ] Changes fit into canonical modules documented in `AGENTS.md` and `docs/ARCHITECTURE.md`.
- [ ] `v.mod` retains `dependencies: []` (zero external VPM or mandatory runtime dependencies).
- [ ] Canonical little-endian (`q_0` = LSB, bitmask `1 << q`) ordering is preserved everywhere.
- [ ] Simulator allocations enforce checked `i64` & 32-bit slice-element OOM admission controls.

## Verification Checklist
- [ ] `v fmt -verify` passes on changed `.v` files
- [ ] `python3 tools/audit_public_docs.py --summary` reports `missing_public_docs=0`
- [ ] Sequential package tests (`./bin/test`) pass locally (default and `--prod`)
- [ ] `v check-md -hide-warnings` passes on modified Markdown files
- [ ] `python3 tools/verify_numpy.py` differential checks pass (`max tol <= 1e-10`)
