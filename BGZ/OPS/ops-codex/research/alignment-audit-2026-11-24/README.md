# Coupled alignment / unwinding audit

[Report](REPORT.md) contains the matched score table, an explicit one-patch choice, B1's signed per-carrier outcomes, topology and projection findings.

Run from `C:\Users\blaur\projects\theory`:

```powershell
$auditPython = 'C:\Users\blaur\anaconda3\envs\glyphnet\python.exe'
& $auditPython -X utf8 -B projects/ops-antigravity/research/rcmt_twist_alignment_vs_annihilation.py
& $auditPython -X utf8 -B projects/ops-codex/research/alignment-audit-2026-11-24/audit.py
& $auditPython -X utf8 -B projects/ops-codex/research/alignment-audit-2026-11-24/checks.py
```

The main independent audit takes about22 seconds; additional checks about2 seconds. Python3.12.4 and NumPy1.26.4 were already installed. No original source is modified. Rerunning overwrites this experiment's generated numerical outputs only.

| Artifact | Contents |
|---|---|
| `headlines.txt` | Complete original harness reproduction |
| `matched.json` |10,240 individual signed candidate endpoints, edit supports, mode acceptance counts, sweep traces, current/frozen-anchor scoring and domains |
| `coverage.json` | Eight scenarios ×20 patches, flat kernel dimensions and enumerated bank sizes |
| `summary.json`, `matched-table.json` | Matched policies, score ranges and accepted event counts |
| `B1-signed.json` | Original B1 sequence, A and B separately, without zero clipping |
| `topology.json` | Incidence ranks, eleven-cycle basis and initialized holonomies |
| `A2-footprints.json` | Actual seam trial logs; empty because none passes the proposal filter |
| `additional-checks.json` | All200 ordered supplied-cut pairs, one-frame bivector counterexample, one-bridge cycle counterexample |
| `projection.json` | Original/frame-changed routing records, common-frame path convention and covariance test, vertex/tetrahedron maps |
| `manifest.json`, `artifact-manifest.json` | Source/code and deliverable hashes |

Scoring all candidates is a controlled one-event comparison with an external patch scheduler. The newly supplied local parity enumerator is an audit adapter. It does not establish that the original harness autonomously discovers or recruits those events. No broad γ sweep, long OPS simulation, continuous optimizer proof or physical projection is performed.
