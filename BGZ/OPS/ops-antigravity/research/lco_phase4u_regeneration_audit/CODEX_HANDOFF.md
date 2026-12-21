# Phase 4U Codex Handoff | Relational Mismatch Regeneration Audit

**Artifact directory:** `projects/ops-antigravity/research/lco_phase4u_regeneration_audit/`  
**Full report:** [FINAL_REPORT.md](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/FINAL_REPORT.md)  
**Preregistration:** [PREREGISTRATION.md](file:///C:/Users/blaur/projects/theory/projects/ops-antigravity/research/lco_phase4u_regeneration_audit/PREREGISTRATION.md)

---

## Audit Outcome Summary

1. **Single-link 84 → 31 reproduction:** Verified to machine precision (independent Gram vs factor max diff `1.38e-13`; `0.0` diff vs `one1.npz[:8]`; step-refinement error `5.89e-7` for $h=1.0$ vs $0.25$).
2. **Causality & analytical bounds:** Separated the **2,900× instantaneous write-injection jump** in `active_score` at $t = 0^+$ from the genuine but modest **one-off** propagation onto untouched original edges (`registered_score` $+41\%$, `untouched_v_score` $+30\%$ by $t=24000$). Proved exact finite edit bounds for 4T ($\le 24$ births for `birth`; $\le 456$ total edits for `literal`/`weight`) and proved that fixed-graph 4R/4S flow is **not** a global potential gradient flow (Riemannian Jacobian antisymmetry `1.20%` on 8-regular, `1.08%` on 97-edge), so topology freezing alone does not analytically rule out fixed-graph motion.
3. **Minimal local reversible extension (`rev_local`):** Self-quenches / fails to sustain recurring regeneration over $T = 48000$ (`0` rebirths on `native`, `1` on `random`, `7` across 4 `late` trials, dropping to `1` rebirth at `period=512`). Replacing ~17% of original native edges destroys the tripartite collapse symmetry and converts the graph into a disordered 8-regular graph where pairs no longer align above $0.75$.

---

## Sharpest Counterexample

**Two-part counterexample to interpreting Phase 4T's `84 → 31` single-link result as bulk cluster breakup or rank-2 regeneration:**

1. **Threshold-cliff counterexample (`task1_pair_distribution.json`, `task1_single_link_trials.csv`):**
   - At $\tau = 0.99$, `within` separates 53 of 84 near pairs (13 touching `{u, v}` + 40 excluding `{u, v}`).
   - However, **all 40 non-endpoint separated pairs remain tightly clustered in $G_{ij} \in [0.9514, 0.9879]$** (median `0.9867`), whereas the 13 endpoint-incident pairs genuinely break apart ($G_{ij} \in [-0.2278, 0.6585]$).
   - Lowering the threshold from `0.99` to `0.95` drops non-endpoint separations from **40 to 0** (`84 → 71` in 8/8 trials).
2. **Exact rank-2 vs 3D-escape / roundoff counterexample (`task1_rank2_vs_gram_roundoff.csv`):**
   - When algebraic rank $\le 2$ is enforced via explicit 2D factors ($X \in \mathbb{R}^{24 \times 2}$), adding the single within-cluster link `(10, 15)` triggers the unstable anti-symmetric saddle mode ($\lambda \approx +2.24$) even from IEEE-754 roundoff in $\sqrt{3}/2$, but converges to **39** near pairs (`G_uv = +0.1504`, `PR = 1.9994`, `rank = 2`)—**not** 31.
   - Reaching **31** (`G_uv = -0.2278`, `PR = 2.2386`) requires a **3rd dimension**—which in `long_32.npz` amplifies pre-existing $\sim 1.5\times 10^{-4}$ out-of-plane eigenvalues, and in 24×24 floating-point Gram arithmetic on exact rank-2 (`eps = 0`) is spuriously created by `6.62e-16` roundoff violating exact congruence rank preservation (`rank 2 → 3`).

---

## One Recommended Next Test

**Test non-potential fixed-graph dynamics vs attractive-repulsive (frustrated) local couplings on a fixed sparse graph without external clocks or degree-floor scaffolds:**
- Because Task 2 proved that the fixed-graph 4R/4S flow is **not** a global gradient flow ($\|H_{\text{asym}}\|_F / \|H\|_F \approx 0.012$) while purely repulsive 4R/4S + reversible alignment births self-quench into disordered 8-regular equilibria (Task 3), the sharpest next test is whether a **purely local, non-gradient (e.g., asymmetric or sign-frustrated / transport-coupled $O(d)$) fixed-graph or reversible-contact law** can exhibit sustained non-decaying motion (limit cycles or recurring state-driven contact turnover) on generic random 8-regular starts—evaluated strictly on fixed-edge mismatch, late-window Gram speed, and step-refinement convergence without any degree-floor scaffold or tripartite symmetry.

---

## Reproducibility Index

Run from `projects/ops-antigravity/research/lco_phase4u_regeneration_audit/` with single-thread env vars and `C:\Users\blaur\anaconda3\envs\glyphnet\python.exe -B`:
1. `task1_single_link_audit.py` → `task1_single_link_trials.csv`, `task1_symmetry_check.csv`, `task1_rank2_perturbation_ladder.csv`, `task1_step_refinement.csv`, `task1_summary.json`
2. `task1_addendum.py` → `task1_rank2_vs_gram_roundoff.csv`, `task1_pair_distribution.json`
3. `task2_causality_audit.py` → `task2_denominator_decomposition.csv`, `task2_causality_timeseries.csv`, `task2_summary.json`
4. `task3_reversible_policy.py` → `task3_main_trials.csv`, `task3_cadence_step_checks.csv`, `task3_summary.json`
