# Phase A independent audit

[Report](REPORT.md) · `claims.json` (statuses) · `manifest.json` (provenance).

From PowerShell:

```powershell
Set-Location C:\Users\blaur\projects\theory
$phaseAuditPython = 'C:\Users\blaur\anaconda3\envs\glyphnet\python.exe'
$phaseAuditDir = 'projects/ops-codex/research/phase-a-audit-2026-11-28'
& $phaseAuditPython -X utf8 -B "$phaseAuditDir/core.py"
& $phaseAuditPython -X utf8 -B "$phaseAuditDir/symmetry.py"
& $phaseAuditPython -X utf8 -B "$phaseAuditDir/topology.py"
& $phaseAuditPython -X utf8 -B "$phaseAuditDir/extra.py"
& $phaseAuditPython -X utf8 -B "$phaseAuditDir/verify.py"
```

Run in this order. Existing Python3.12.4, NumPy1.26.4, SciPy1.16.3, NetworkX3.5 are used. No dependency installation. Sources and Carbon outputs are read only; generated artifacts stay here. `-B` avoids source-tree caches. Execution is CPU-only, approximately45 seconds total; no historical simulations or dynamics run.

| Artifact | Contents |
|---|---|
| `ensemble.json` | Independently derived cycles, carriers, pointed identities, all parent simplices, dual faces/edges |
| `matrices.npz` | Independent coboundaries, opposite-edge/belt/cone matrices and four incidence matrices |
| `core-results.json`, `single-edge.json` | Counts, full overlap distributions, ranks, all720 elementary responses,12-edge witness components |
| `symmetries.npz`, `symmetry-results.json` | All14400 verified permutations, orientations/transversals,43 pair-orbits,35 classes, stabilizer generators, C5 basis rows |
| `topology-results.json` | All720 cohomologies; representative links, boundaries, explicit elementary collapse certificates and spines |
| `kernel.json` | Independent93-dimensional unresolved basis and gauge-independent curvature images |
| `extra-results.json` | Singular link counterexample, dual reference isomorphism, witness bounds/examples, full-parent C5 result, junction controls |
| `full-parent-C5-resolution.json` |601 independent closed cycles, each with an explicit order-five symmetry preserving it |
| `verification-results.json` | Independent certificate replay and exact saved-matrix/span comparisons |
| `claims.json`, `stage-runtimes.json`, `manifest.json`, `artifact-manifest.json` | Determinations, timing, input/code/output hashes |

Each stage has captured stdout/stderr from the successful audit. Homology, ranks and parity use arbitrary-precision bit-packed F₂ arithmetic. Orthogonal flag realization and coordinate reference verification use tolerances; native adjacency and combinatorial checks are exact. Gauge-fixed bases are disclosed choices, not intrinsic supports. Optional full modular representation classification and global minimum-weight proofs are not claimed.
