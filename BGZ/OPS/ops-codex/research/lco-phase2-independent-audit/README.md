# LCO Phase 2 independent audit

Codex · 2026-12-01 · research findings only

Start with [FINAL_REPORT.md](FINAL_REPORT.md). The actual audit target is `projects/ops-antigravity/research/lco_phase2_causal_propagation`; the assignment’s `projects/OPS/ops-antigrav/...` path is stale. All authoritative inputs and previous packages were read-only.

## Reproduce

Run from this directory in PowerShell with the already installed environment:

```powershell
$lcoPython = 'C:\Users\blaur\anaconda3\envs\glyphnet\python.exe'
& $lcoPython -X utf8 -B source_replay.py
& $lcoPython -X utf8 -B audit_repairs.py
& $lcoPython -X utf8 -B enumeration_audit.py
& $lcoPython -X utf8 -B experiments_abc.py
& $lcoPython -X utf8 -B experiments_dh.py
& $lcoPython -X utf8 -B experiments_efg.py
& $lcoPython -X utf8 -B make_tables.py
& $lcoPython -X utf8 -B -m pytest -q -p no:cacheprovider test_audit.py
& $lcoPython -X utf8 -B verify_audit.py
```

The replay redirects Carbon’s runner output into `results/carbon_replay/`. Do not run the original runner directly in its source package. Every independent experiment writes here. The source test command is:

```powershell
& $lcoPython -X utf8 -B -m pytest -q -p no:cacheprovider ../../../ops-antigravity/research/lco_phase2_causal_propagation/tests
```

The source replay took about 30 seconds including independent evaluator checks. The bounded extensions take a few minutes in total. No dependency installation, original OPS long-running simulation, graph growth or production policy change is involved. Python 3.12.4, NumPy 1.26.4 and Matplotlib 3.10.7 were available. Source and independent pytest logs are saved in `results/`.

## Package map

- `core.py`: independent state, mismatch, six profiles, local proposals, commit/skip runner and disjoint shell accounting. It imports no subject scorer, mutator or scheduler.
- `fixtures.py`: independently built BW0/BW1/BW3/MW fixtures and generalized cells.
- `source_replay.py`: numerical interception of the subject evaluator, redirected original pipeline, input manifests and exact saved-result comparison.
- `audit_repairs.py`: constructive witness reconstruction, genuinely triple-word controls, conditioning counterexamples, polar check, unknown-status control and input validation probes.
- `enumeration_audit.py`: exact integer cardinal-bank enumeration and initiating-footprint counterexample.
- `experiments_abc.py`: independent witnesses/interventions, 2,780 prepared-state perturbation trials, generalized thresholds and embedded balanced/signed witnesses.
- `experiments_dh.py`: 56 competing-bank runs, a complete 64-leaf continuation domain, and 756 memory/profile runs.
- `experiments_efg.py`: 14 published receiving cases plus two factory extensions, 26 structural controls, common-frame/gauge/path diagnostics, 112 angular probes and 16 accommodation/generator controls.
- `results/`: configurations, initial states, signed scores, per-edge deltas, local footprints, matched branch traces, shell totals, acceptance margins and negative results. Compressed JSONL files are streamable with Python’s `gzip` and `json` modules.
- `RESULT_TABLES.md` and `figures/`: generated descriptive tables and scientific plots.
- Required reports: [reproduction](INDEPENDENT_REPRODUCTION.md), [mathematics](MATHEMATICAL_AUDIT.md), [robustness](PROPAGATION_ROBUSTNESS.md), [thresholds](GENERALIZED_THRESHOLD_CELLS.md), [collective accommodation](COLLECTIVE_ACCOMMODATION.md), [resistance and memory](STRUCTURAL_RESISTANCE_AND_MEMORY.md), [scope](ADMISSIBILITY_SCOPE_AUDIT.md), [negative results](NEGATIVE_RESULTS.md), [assumptions](ASSUMPTIONS_AND_OPEN_QUESTIONS.md), [contracts](UPSTREAM_CONTRACT_INVENTORY.md).

All paths in source citations are relative to `theory/`; `S/` abbreviates `projects/ops-antigravity/research/lco_phase2_causal_propagation/`. The manifest records file content, not just containing repository revisions. The non-repository assignment inspected was user attachment `6252dc03-c00d-45a1-ace6-491c3b1dfdae/Pasted text.txt`.

Evidence labels distinguish exact mathematics, independent computational witnesses, empirical trends within the tested domain, conditional results, negative results and unresolved hypotheses. Saved JSON agreement is a replay result; the separate arithmetic and interventions supply the independent checks.
