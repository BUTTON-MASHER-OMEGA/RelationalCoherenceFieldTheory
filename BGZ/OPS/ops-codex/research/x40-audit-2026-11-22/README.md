# X₄₀ audit artifacts

**Result:10/160 adjacent-star unions admit a flat central-sign loop flip on X₄₀.** The original0/40 single-star result is independently certified. A14-edge witness fits the patch centered at108 and113.

- [Report](REPORT.md): construction, SIM15 provenance caveat, explicit witness and scope.
- `audit.py`: independent source-geometry reconstruction and exact binary solver/checks.
- `results.json`: complete carrier simplices, all40 independent certificates, all40 supplied certificates checked independently, and witnesses/certificates for every adjacent pair under both union conventions. It also records the explicit14-edge counterexample and full generator permutations/mapping.
- `summary.json`: counts and selected witness.
- `manifest.json`: input hashes, source commits, code hash and runtime.
- `subject-certificates.stdout.txt`: bounded replay of the supplied nested solver on X₄₀.
- `audit.stdout.txt`, `audit.stderr.txt`: captured successful run (stderr empty).

Exact command from the theory directory:

```powershell
& C:\Users\blaur\anaconda3\envs\glyphnet\python.exe -X utf8 -B projects/ops-codex/research/x40-audit-2026-11-22/audit.py
```

This regenerates results in this directory in about four seconds. It imports definitions from SIM15.0 but does not run its main, construct the full symmetry-group census, execute long simulations, enumerate39-dimensional global solution spaces, or run the broader carrier sweep. Source inputs remain unchanged. No dependency installation is required in the recorded environment.
