# Implementation Corrections & Audited Baseline — LCO Phase 3

All corrections are implemented in the isolated Phase 3 library (`lco_p3_core/`) and verified in `tests/test_preflight_phase3.py` (`results/preflight_summary.json`). No files in Phase 1, Carbon Phase 2, `ops-codex`, `rcf`, or `rcmt` were modified.

---

## 1. Repair of Codex-Identified Implementation Defects

### Defect 1: False Certified Negative Frame-Equivalence Verdicts on Nearly Dependent States
- **Audit Finding (`ops-codex/research/lco-phase2-independent-audit/audit_repairs.py`):** On a 2-vertex tree in $\mathbb{R}^2$ with modes $(1, 0)$ and $(\cos\epsilon, \sin\epsilon)$ at $\epsilon = 1.01\times 10^{-8}$, applying genuine site-local $O(2)$ transformations caused `24/40` trials in Phase 2 to return `equivalent=False, certified=True, status='inequivalent'`. Two distinct flaws interacted:
  1. `b_mat_b @ np.linalg.inv(b_mat_a)` had condition number $\sim 2/\epsilon \approx 2\times 10^8$, amplifying float64 rounding into a $3.65\times 10^{-8}$ non-orthogonality of $Q_{\mathrm{root}}$ (and symmetric polar projection `U @ Vt` mixed noisy small-singular-value columns equally into the dominant singular vector).
  2. Failed witness reconstruction (`max_rec_err > tol`) and finite sampled intertwiner searches were erroneously reported as `certified=True` inequivalence.
- **Phase 3 Repair (`lco_p3_core/state.py`):**
  1. **Ordered-QR Singular-Subspace Alignment (`_ordered_qr_orthonormalize`):** Maps right singular vectors ordered by descending singular value $\sigma_1 \ge \sigma_2 \ge \dots$ and orthonormalizes via QR with positive diagonal $R$, preserving dominant singular directions to $O(\epsilon_{\mathrm{mach}})$ while confining $O(\epsilon_{\mathrm{mach}}/\sigma_k)$ error to directions where pulled-back vectors have amplitude $\sigma_k$, giving $O(\sigma_k \cdot \epsilon_{\mathrm{mach}}/\sigma_k) = O(\epsilon_{\mathrm{mach}})$ reconstruction error uniformly across all $\epsilon \ge 0$.
  2. **Three-Valued Epistemic Verdict Contract:**
     - `certified_equivalent` (`equivalent=True, certified=True`): requires an explicit verified `{Q_v in O(d)}` witness (`max_witness_reconstruction_err <= tol`), optionally returned directly via `return_witness_frames=True`.
     - `certified_inequivalent` (`equivalent=False, certified=True`): returned **only** when a conditioning-free invariant fails (schema, edge/memory scalar mismatch, condition-1 tree-pullback Gram matrix, full-space ordered word traces/determinants up to length 3, or a well-separated full-rank linear intertwiner system with $\sigma_{\min} > 10^{-5}$).
     - `unresolved_numerical` (`equivalent=False, certified=False`): returned whenever conditioning-free invariants match within tolerance yet numerical witness reconstruction or finite intertwiner sampling does not certify a witness.
- **Verification:** `40/40` near-dependent controls (`eps in {1.01e-8, 2e-8, 1e-7, 1e-6, 1e-4}`) certify `equivalent=True` with max reconstruction error $< 10^{-13}$ and **`0` false certified inequivalences**; `15/15` multi-dimension (`d=2,3,4,6,8`) controls pass; the 5D commuting-diagonal genuine triple-word obstruction certifies `certified_inequivalent`; and injected unresolved intertwiner cases return `certified=False, status='unresolved_numerical'`.

### Defect 2: Constraint-Object Identifier Mismatch Corrupting Incident Indexing
- **Audit Finding:** Passing `transport_updates={'e': RelationalConstraint('wrong_ID', ...)}` succeeded in Phase 2, overwriting constraint key `'e'` with an object carrying `.cid == 'wrong_ID'` and causing subsequent `KeyError('e')` on incident lookups.
- **Phase 3 Repair (`lco_p3_core/state.py`, `lco_p3_core/evaluator.py`):**
  - `RelationalState.__init__` (mapping input), `RelationalState.with_updates`, and `ProposedEventEvaluator.evaluate` all enforce `upd.cid == cid`.
  - Mismatched constraint IDs return `admissible=False` cleanly during evaluation and raise `ValueError` prior to any state mutation during direct commit attempts (`canonical_sha256()` unchanged).

---

## 2. Adoption of Corrected Phase 2 Baseline Results

All Phase 3 code, baselines, and reports incorporate the independent Phase 2 Codex audit corrections (`results/preflight_summary.json`):

1. **Four-stage `BW3` carrier size:** `32` vertices and `31` edges (`14` vertices and `13` edges for 1-stage).
2. **`BW3` downstream receiver `P1` score deltas:** `-0.140625` (`-9/64`, from `1.000000 -> 0.859375`) when predecessor commits, and `+0.078125` (`+5/64`) when predecessor is skipped; single-counted $L$ progresses `17 -> 18 -> 19 -> 20 -> 21 -> 22` with $B = 3, R = 4$ per downstream stage.
3. **Six-topology cardinal enumeration baseline:** `6,336` symmetry-reduced / `25,344` full states (`triangle` has `128` reduced / `512` full states), with `0` qualifying two-step concrete pairs.
4. **Initial-anchor $\gamma = 0.5$ non-suppression:** Exact `BW3` `P1` score deltas with initial-mode anchors are $\Delta C_{\mathrm{seed}}(\gamma) = \frac{-27 - 4\gamma + 7\gamma^2}{64} = -0.42578125$ and $\Delta C_{\mathrm{stage}}(\gamma) = \frac{-9 - 2\gamma + 7\gamma^2}{64} = -0.12890625$ at $\gamma = 0.5$, remaining strictly negative across all $\gamma \in [0, 1]$.
5. **Prepared memory tension causality:** Spine anchors at $135^\circ$ with $\gamma = 0.75 > 1/\sqrt{2}$ causally enable the 4-stage `BW3` cascade under dispersion-free `P5_initiating_mean`, while under `P1_initiating_B1` they make downstream stages admissible **even in the skip branch** (removing seed causal necessity).
6. **Relational orientation diagnostics:** Raw coordinate Procrustes fractions depend on site-frame and across-snapshot root-frame conventions (`0.790667`, `0.925135`, `0.963393` at $c = 1, 2, 4$ on tight $K_8$ in the frozen frame); Phase 3 replaces coordinate-dependent orientation assertions with spanning-tree-transported pairwise Gram matrices and transported shape residuals.
