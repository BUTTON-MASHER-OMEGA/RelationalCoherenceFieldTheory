# X₁₅ independent audit

[Report](REPORT.md), executable `audit.py`, raw `results.json`, provenance `manifest.json`, and captured subject/audit stdout and stderr are in this directory. The subject inputs and repository sources were read only. No broad sweep was run.

From PowerShell:

```powershell
Set-Location C:\Users\blaur\projects\theory
$x15Python = 'C:\Users\blaur\anaconda3\envs\glyphnet\python.exe'
& $x15Python -X utf8 -B projects/ops-antigravity/research/rcmt_finite_relational_twist_audit.py
& $x15Python -X utf8 -B projects/ops-codex/research/x15-audit-2026-11-22/audit.py
```

The first command reproduces the supplied harness in about one second. The second independently reconstructs repository geometry, then runs exact binary ranks, simplicial collapses, bounded core edits of support≤4, four15-sweep matched/control runs, receiver lifecycle probes, frame tests, and rotation-action checks in about five seconds. It regenerates only `results.json` and `manifest.json` in this workspace. It uses Python3.12.4 and NumPy1.26.4 already installed; no installation or old OPS simulation is involved. `-B` prevents source-tree cache writes.

Important `results.json` keys:

| Key | Evidence |
|---|---|
| `geometry`, `topology` | Derived loops/apices and every filled simplex; independent F₂ ranks |
| `collapse_certificate`, `collapse_remainder` | Checkable elementary collapse to the lower pentagon |
| `bounded_support_search`, `generic_support_lower_bound`, `minimal_supports` | Counts and all ten minimum-support edits; general group-valued support obstruction below four |
| `moves`, `atomic_star_descent` | Declared move probes, per-step reset, atomic endpoint-flat attack and local score decrease |
| `matched_runs` | Four full endpoint/step traces, individual receiver records, accepted policy events |
| `receiver_control`, `external_chord_independence_control` | Snapshot/no-decay and independently perturbed-state witnesses |
| `frame_checks`, `clamp_frame_control` | Frame-covariant verdicts and required clamp-input transformation |
| `rotation_powers`, `rotation_actions` | Quaternion identities, actual vertex permutations and candidate action |
| `audit_constructed_combined_rotation_lift` | Explicitly added geometric-conjugation/fiber-left-action lift at1,5,10 steps |

Boolean assertions in the audit are verification checks, not assertions that the motivating physical interpretation succeeds. Floating-point quantities are tolerance-checked; cohomology ranks and support parity tests use exact binary arithmetic. `audit.stderr.txt` and `subject-replay.stderr.txt` are empty for the successful captured runs.
