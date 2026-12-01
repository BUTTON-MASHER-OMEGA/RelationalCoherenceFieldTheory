# LCO Phase 1 independent audit

Codex · 2026-11-29 · research findings only

Start with [FINAL_REPORT.md](FINAL_REPORT.md). Carbon’s original package and upstream contracts are unchanged. No geometry-specific simulations, dependency installation, graph growth or production-policy changes were performed.

## Findings and artifacts

- [Mathematical audit and corrected scaling](mathematical-audit.md).
- [Contract compliance and implementation defects](contract-compliance.md).
- [Refinement behavior, locality, recurrence and limitations](refinement-behavior.md).
- [Acceptance-profile comparison tables](acceptance-profile-comparison.md).
- [Coarse-graining limits and capacity definitions](coarse-graining-and-capacity.md).
- [Assumptions and unresolved definitions](assumptions-and-open-questions.md).
- `results/`: reproduced A–F and section-14/15 JSON files; independent numerical checks; matched proposal/event ledgers; regional histories; finite transition graphs; depth-three continuation trees; counterexamples; source hashes and provenance.
- [Scientific evidence figure](figures/audit-evidence.png): corrected scaling, moment counterexample, exact P6 recurrence. The figure was visually inspected.

## Reproduction

Run from this directory in PowerShell. The interpreter was already installed; no environment changes are needed.

```powershell
$lcoPython = 'C:\Users\blaur\anaconda3\envs\glyphnet\python.exe'
& $lcoPython -X utf8 -B audit_subject.py
& $lcoPython -X utf8 -B refinement_experiments.py
& $lcoPython -X utf8 -B continuous_continuations.py
& $lcoPython -X utf8 -B counterexamples.py
& $lcoPython -X utf8 -B summarize_results.py
& $lcoPython -X utf8 -B verify_audit.py
& $lcoPython -X utf8 -B -m pytest -q -p no:cacheprovider ../../../ops-antigravity/research/lco_phase1_foundations/tests
```

Each command writes only to this audit directory, except pytest, which runs without bytecode or cache output. The subject runner is deliberately not invoked: its default output destination is Carbon’s package. `audit_subject.py` calls the fixture routines and saves their returned objects here. Typical observed total execution is roughly one minute; no original OPS simulations are launched. Exact timings are in `results/replay_summary.json`.

Python 3.12.4, NumPy 1.26.4, NetworkX 3.5 and Matplotlib 3.10.7 were used. Seeds, graph definitions, memory rules, proposal banks, tolerances and schedules are recorded in the configuration JSON files. `results/provenance.json` records repository commits and inspected contract hashes. Carbon’s package was untracked at inspection, so its containing repository SHA does not version these artifacts: the 33-file before/after SHA256 manifests identify the audited package itself. The assignment was a user-supplied non-repository attachment, `02cc02ae-66fb-4a56-9fe5-3fffdd12eb1d/Pasted text.txt`.

## Evidence levels

**Derived** means an explicit mathematical consequence under stated assumptions. **Independently verified** means a separate calculation or adversarial check, not just a successful fixture replay. **Replayed** means Carbon’s supplied routines reproduce the recorded data. **Observed** means a particular declared experiment. **Unknown** marks an untested extension. No result is promoted into an RCF/RCMT requirement.

`subject_numeric_checks.jsonl.gz` contains 16,658 independent checks against reproduced evaluator calls. `proposal_event_ledger.jsonl.gz` and `regional_histories.jsonl.gz` cover 540 finite-bank runs. `continuous_proposals.jsonl.gz` and `continuous_regions.jsonl.gz` cover 72 local interpolation runs. `finite_transitions.jsonl.gz` enumerates accepted alternatives on the complete declared finite spaces, rather than just one witness per initial state. Compressed JSONL files can be streamed using Python’s standard `gzip` and `json` modules.

Source references in the reports are relative to `theory/`. `S/` abbreviates `projects/ops-antigravity/research/lco_phase1_foundations/`.
