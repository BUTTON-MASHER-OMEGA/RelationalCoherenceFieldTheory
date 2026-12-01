# Twist-preserving alignment: independent bounded experiment

2026-11-22. Exploratory research only; no architectural promotion.

**Result:** the tested adapter permits internal refinement with a nontrivial loop observable, but does not demonstrate the proposed combination under increasing external influence. Closure persistence is imposed by the fixed connection's gauge orbit. All nine local connection-update adversaries flatten it. No projection-scale operator is defined.

- [Architecture audit](ARCHITECTURE.md): source authority, mathematics, adapters and gaps.
- [Research report](REPORT.md): findings and answers to the six assignment questions.
- [A–G results and criteria](RESULTS.md): explicit scientific outcomes and verification limits.
- `protocol.json`: seeds, parameters, acceptance rule and stopping criteria.
- `raw-runs.jsonl.gz`: 167 JSON records, including sweep observations, accepted vertex/edge events, final anchors and parameters. Continuation records contain cumulative events.
- `runs-summary.json`: the same run headers and endpoint diagnostics without traces/events/anchors.
- `mode-pruning.json`, `continuous-unwinding.json`, `connection-spectrum.json`: additional controls.
- `analysis.json`, `analysis.txt`, `constraint-sweep.png`: summaries of recorded results; shaded ranges are not confidence intervals.
- `source-manifest.json`: inspected source SHA-256s, repository commits, code and protocol hashes, source-preservation check.

## Reproduce from the theory directory

PowerShell, using the existing environment actually checked here (Python 3.12.4, NumPy 1.26.4, Matplotlib 3.10.7):

```powershell
Set-Location C:\Users\blaur\projects\theory
$twistPython = 'C:\Users\blaur\anaconda3\envs\glyphnet\python.exe'
$twistWorkspace = 'projects/ops-codex/research/twist-alignment-2026-11-22'
& $twistPython -X utf8 -B "$twistWorkspace/repository.py"
& $twistPython -X utf8 -B "$twistWorkspace/test_experiment.py"
& $twistPython -X utf8 -B "$twistWorkspace/run_experiments.py"
& $twistPython -X utf8 -B "$twistWorkspace/analyze.py"
```

The system `python` alias was inaccessible in this session; use the explicit interpreter. No dependencies were installed. The runner overwrites only this experiment's numerical artifacts. Geometry construction takes about three seconds; the complete runner takes about thirteen seconds, rather than running historical OPS simulations. `-B` prevents Python cache writes into imported research sources. Small floating-point differences across numerical-library versions can affect strict/tied decisions; compare scientific outcomes as well as hashes.

`repository.py` imports upstream geometry and the abstract LCO interface. `lco_adapter.py` implements the documented example score and a separate local policy. `simulation.py` supplies the experimental carrier, connection, ports, memory mutation and schedules. `run_experiments.py` executes A–G plus resolution/dispersion controls. `test_experiment.py` verifies algebra, scoring and symmetry controls. `analyze.py` reads only this run's artifacts.

Prior agent outputs and experimental prototypes were not inspected or reused. Normative source files remain unchanged. Inspection was targeted, not an exhaustive audit of RCF/RCMT.
