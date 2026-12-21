# Phase 4M — Independent Relational Inertia Audit

Independent adversarial audit of Codex Phase 4L (`projects/ops-codex/research/lco-phase4l-inertia/`) and inherited Phase 4E dynamics under RCF/RCMT contracts.

## Deliverables

- [FINAL_REPORT.md](FINAL_REPORT.md) — Complete synthesis, explicit answers to all 8 audit questions, and separated findings.
- [IMPLEMENTATION_AUDIT.md](IMPLEMENTATION_AUDIT.md) — Investigation A: bit-for-bit reproduction, gradient/Schur checks, and optimizer ablations.
- [PROTOCOL_PREREGISTRATION.md](PROTOCOL_PREREGISTRATION.md) — Sealed experimental protocol for Investigations B–F on fresh seeds `2100..2411`.
- [RESULT_TABLES.md](RESULT_TABLES.md) — Consolidated tables for Investigations A–F with exact denominators.
- [NEGATIVE_RESULTS.md](NEGATIVE_RESULTS.md) — Dedicated record of falsified hypotheses and failed predictors.
- [CODEX_HANDOFF.md](CODEX_HANDOFF.md) — Concise technical handoff with three-line artifact proof and next decisive test.

## Code, Data, Verification & Plots

- `core_engine.py` — Self-contained single-thread 16-module dynamics (Armijo & unnormalized flow), Hessian/Schur stiffness metrics, and diagnostics.
- `audit_reproduce.py` $\to$ `audit_reproduction.json` — Investigation A reproduction & optimizer/order ablations.
- `exp_b_relaxation.py` $\to$ `exp_b_relaxation.csv`, `exp_b_summary.json` — Investigation B (`T = 0..128`, seeds `2100..2111`).
- `exp_c_history.py` $\to$ `exp_c_history.csv`, `exp_c_summary.json` — Investigation C (6 histories, seeds `2200..2211`).
- `exp_d_dominance_accommodation.py` $\to$ `exp_d_dominance.csv`, `exp_f_sweep_anatomy.csv`, `exp_d_f_summary.json` — Investigations D & F (seeds `2300..2311`).
- `exp_e_predictors.py` $\to$ `exp_e_predictors.csv`, `exp_e_summary.json` — Investigation E (held-out seeds `2400..2411`).
- `verify_and_plot.py` $\to$ `verification_report.json` (`PASS`), `plot_b_u_shape.png`, `plot_a_optimizer_ablation.png`, `plot_f_accommodation_anatomy.png`.

## Reproduction (PowerShell, 1 CPU Thread)

```powershell
$env:OPENBLAS_NUM_THREADS='1'; $env:MKL_NUM_THREADS='1'; $env:OMP_NUM_THREADS='1'
$py = 'C:\Users\blaur\anaconda3\envs\glyphnet\python.exe'
$dir = 'C:\Users\blaur\projects\theory\projects\ops-antigravity\research\lco_phase4m_inertia_audit'
& $py -B "$dir\audit_reproduce.py"
& $py -B "$dir\exp_b_relaxation.py"
& $py -B "$dir\exp_c_history.py"
& $py -B "$dir\exp_d_dominance_accommodation.py"
& $py -B "$dir\exp_e_predictors.py"
& $py -B "$dir\verify_and_plot.py"
```
