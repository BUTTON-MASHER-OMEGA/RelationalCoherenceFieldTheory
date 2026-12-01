# Phase B1 independent audit

[Research report](REPORT.md) contains endpoint, frozen-event and continuation tables plus the scoring correction and limitations.

Run from PowerShell:

```powershell
Set-Location C:\Users\blaur\projects\theory
$b1AuditPython = 'C:\Users\blaur\anaconda3\envs\glyphnet\python.exe'
$b1AuditDir = 'projects/ops-codex/research/phase-b1-audit-2026-11-29'
& $b1AuditPython -X utf8 -B "$b1AuditDir/common.py"
& $b1AuditPython -X utf8 -B "$b1AuditDir/frozen.py"
& $b1AuditPython -X utf8 -B "$b1AuditDir/continue_runs.py"
& $b1AuditPython -X utf8 -B "$b1AuditDir/derived_audits.py"
& $b1AuditPython -X utf8 -B "$b1AuditDir/controls.py"
& $b1AuditPython -X utf8 -B "$b1AuditDir/historical.py"
& $b1AuditPython -X utf8 -B "$b1AuditDir/analyze.py"
& $b1AuditPython -X utf8 -B "$b1AuditDir/responses.py"
& $b1AuditPython -X utf8 -B "$b1AuditDir/verify.py"
```

Uses existing Python3.12.4 / NumPy1.26.4 / NetworkX3.5 / Matplotlib3.10.7. No installation. Sources and original Phase B1 files are read only. No old OPS simulation is launched. Eight-sweep continuation budgets and seeds are fixed in `protocol.json`; runtime is several minutes for the complete audit, dominated by continuation and recorded exhaustive checks. Individual timed phases are retained where measured. `-B` prevents source-tree caches.

| Artifacts | Evidence |
|---|---|
| `operations.py` | Independent diagnostic-blind numeric proposer/scorer/commit engine |
| `endpoints.json`, `*-endpoint-verification.json` | Independent original replay, checkpoint/hash checks, local scores and diagnostic comparisons |
| `*-frozen.jsonl.gz`, `*-frozen-summary.json` | Every native/pair opportunity from12 frozen states, alpha candidate vectors/scores, E2/E3 commit distinctions, affected-region sensitivity, accepted sequential-order checks |
| `*-initial_final.npz`, `*-events.jsonl.gz`, `*-continuation.json` | Eight matched continuation trajectories with original array/index conventions and exact delta replay |
| `comparative-table.json`, `best-score-witnesses.json`, `minimal-transition-witnesses.json` | Complete tables and explicit local examples |
| `transition-analysis.json`, `continuation-pair-audit.json` | Curvature-changing accepted events, first zero event, all30 accepted continuation pairs with both sequential orders |
| `component-overlaps.json`, `historical-postcommit.jsonl.gz` | Retained-edge component merge/split diagnostics and original accepted-event pre/post-anchor score accounting |
| `controls.json`, `historical-scoring.json` | Covariance/commit/rejection controls and all74,880 original acceptance decisions independently verified |
| `continuation.png` | Scientific plot of recorded trajectories; no physical-time interpretation |
| `protocol.json`, `manifest.json`, `verification.json`, `artifact-manifest.json` | Declared choices, provenance, checks and hashes |

Continuation delta replay requires only its saved initial arrays and accepted ledger records; each field records both previous and next values. Rejected records have empty deltas. `common.replay_delta` verifies previous values; `continue_runs.py` independently replays every generated ledger before saving its final arrays. Native controls and expanded runs share the relative native schedule, but expanded arms perform additional pair opportunities; equal sweep labels are not equal computational work or physical time.

Candidate counts are distinct numeric alpha trials **within each initiating site**, separately from site counts. Pair E2/E3 gates are identical; E3 adds only the native post-accept anchor commit. Global affected-score descent remains a separate diagnostic. New code writes only this research directory. Reproduction overwrites this audit's generated outputs, never original Phase B1 states.
