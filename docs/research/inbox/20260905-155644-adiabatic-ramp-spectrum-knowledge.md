---
id: 20260905-155644-adiabatic-ramp-spectrum-knowledge
project: abacus-periodic-current-debug
created_at: '2026-09-05T15:56:44+08:00'
base_ledger_commit: f6746c22cbfcfaa9a6b6d255c585963d911ba1c6
status: merged
source_session: unrecorded
title: adiabatic-ramp-spectrum-knowledge
---

- [learning] Added a source-preserving technical note that derives the field-only ramp design chain from instantaneous eigenstates through $\dot E$ coupling, shifted-erf continuous/discrete spectra, Nyquist constraints, and paired-timestep optimization. Evidence: `studies/rt-tddft-dialogue-knowledge/05-adiabatic-ramp-spectrum-design.md` (F01-F26).
- [evidence] Archived the user-provided 24,146-byte source without alteration; SHA-256 is `E8CEEE57AF5ACCFE8F1F8A52F5A05A93A4CD95A7DFB7D2A80E9A5233CEC899C7`. Evidence: `studies/rt-tddft-dialogue-knowledge/sources/E-field-ramp-spectrum-design.md` and `SOURCES.md`.
- [repro] Extended `verify_knowledge.py` to validate the new source hash, 26 stable sections, local links, headings, and display-math delimiters; refreshed `VALIDATION.json` with all checks passing. Boundary: these are archive and formatting checks, not TDDFT excitation or convergence validation.
- [repro] Created the personal `formula-first-scientific-notes` skill after user preference confirmation. It preserves substantive content, puts formula-led logic and derivation chains first, expands intermediate steps, records corrections, and follows each project's archive/index/validation conventions. Evidence: `E:/CodexData/.codex/skills/formula-first-scientific-notes/SKILL.md`.
