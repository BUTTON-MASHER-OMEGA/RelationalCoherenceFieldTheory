# Phase 4E — Independent Carbon Audit of Relational Information After Compression

**Package directory:** `C:\Users\blaur\projects\theory\projects\ops-antigravity\research\lco_phase4e_information\`  
**Upstream contracts audited (read-only):** `C:\Users\blaur\projects\theory\rcf\modules\lco\*`, `C:\Users\blaur\projects\theory\rcf\modules\temporal-interface\local-constraint-density.md`, `C:\Users\blaur\projects\theory\rcmt\local\{invariants.md, constraints\*}`, `C:\Users\blaur\projects\theory\rcmt\physics_interface\pipeline\*`.  
**Previous packages audited (read-only):** `C:\Users\blaur\projects\theory\projects\ops-codex\research\{lco-phase4b-composite, lco-phase4c-neighborhood, lco-phase4d-compression}`.  
**Runtime environment:** `C:\Users\blaur\anaconda3\envs\glyphnet\python.exe`, single CPU thread (`MKL=1`, `OpenMP=1`).

---

## 1. Executive Conclusions

1. **Authoritative LCO does not imply the 24-module model or bit conservation:** Upstream LCO (`rcf/modules/lco/lco-core.md`) is a stateless, geometry-neutral evaluation operator $\mathcal{L}:(\{r_i\}, H, m, \gamma) \mapsto C$ built strictly from unit-norm inner products ($\ell_i = 1 - r_i \cdot m$, $\ell_{\text{mem}} = \gamma(1 - H \cdot m)$). Codex's 24-module rigid-24-cell heuristic omits LCO memory ($H$ and $\gamma$ are absent), assumes rigid quaternionic $2T$ blocks on $S^3$, substitutes a soft-exclusion overlap kernel $z = \exp(8(x\cdot y - 1))$, and updates one module at a time by projected $SO(4)$ gradient descent. Under RCMT contracts (`projection.md` §2 non-invertibility; `identity.md` §3 contingent pattern persistence), neither LCO nor RCMT implies microstate invertibility, unitarity, physical radiation, or fundamental information loss.
2. **Phase 4D compression never erased the core's relational bit at peak pressure:** Although exact 600-cell spectral matching (`shell < 1e-4`) drops to `0/24` at peak midpoint (`t = 56`), continuous $SO(4)$- and relabel-invariant core stabilizer chirality $\chi_{\text{core}}(56)$ retains the initial binary state in **`23/24` (`95.8%`, exact permutation $p = 0.0010$)** primary runs (`24/24` under mirror-balanced `ramp_both`, `22/24` under unfrozen `ramp_contacts`). Post-release core 600-cell return (`20/24`, with `20/20` retaining original chirality and all `4/24` `3+2` endpoints also retaining initial chirality sign $\implies$ **`24/24` final core decoding, $p = 0.0005$**) is **elastic relaxation within an un-erased chiral hemisphere**, not erasure followed by recovery.
3. **Paired exterior perturbation is universal (`12/12`), whereas unseen-background exterior decoding fails under pure dot-product ($O(4)$) observables (`12/24 = 50.0%`) and succeeds only for $SO(4)$ chiral observables when unconfounded by background skew:**
   - Flipping $B \in \{0,1\}$ scrambles the post-release exterior's unlabeled 171-pair angle spectrum in **`12/12` matched environments** (median $L_2 = 58.80^\circ$, equal to $1.005\times$ the median distance $58.49^\circ$ between independent random exteriors; disconnected twin $= 0.00^\circ$ in `12/12`).
   - On **unseen backgrounds**, our primary zero-parameter exterior witness `sign(ext_chi_192)` scored only **`15/24` (`62.5%`, $p = 0.5078$, negative)** on unpaired seeds `700..711` because an $8:4$ random right-handed drift in the 12 uncoupled exteriors (`disconnected mean ext_chi = +0.0156`) shifted the midpoint—simultaneously creating a **spurious `18/24` ($75.0\%$, $p = 0.0312$) LOEO shortcut** on a pure-$O(4)$ scalar (`ext_ov_mean_192`) that is provably $50\%$ in an isotropic population.
   - Removing finite-sample background chirality skew via **12 mirror-balanced fresh environments (`720..725` + exact $O(4)$ mirrors)** immediately collapsed pure-$O(4)$ scalar decoding to **exact chance (`12/24 = 50.0%`, $p = 0.654$–$0.750$)** while revealing clean zero-parameter $SO(4)$ chiral exterior decoding (`18/24 = 75.0%`, $p = 0.0312$ for `ext_chi_192` and `20/24 = 83.3%`, $p = 0.0078$ for `ext_ring_chi_192` under `ramp_both`; `22/24 = 91.7%`, $p = 0.0020$ under unfrozen `ramp_contacts`).
4. **Post-release exterior signal comes from direct early pre-compression exposure, NOT late recovery from the compressed core:**
   - Early boundary history (`t = 1..36`, before peak compression) already decodes $B$ at **`21/24` (`87.5%`, $p = 0.0039$)** in the primary run and **`24/24` (`100.0%`, $p = 0.0005$)** in the mirror-balanced run.
   - When pre-peak (`t = 1..56`) exterior imprinting is wiped by swapping the unexposed `t = 56` exterior of the same environment onto the compressed `t = 56` core (`late_from_peak` and `late_contacts`), post-release exterior decoding collapses to **`14/24` (`58.3%`, $p = 0.6250$, negative)** under `ramp_both` and **`16/24` (`66.7%`, $p = 0.1250$, ambiguous/negative)** even under unfrozen `late_contacts`—despite the core still holding `22/24`–`23/24` of the bit at `t = 56` and driving `22/24` ($p = 0.0020$) late boundary asymmetry during unloading (`t = 77..112`). Early contact nucleates chiral order in an unannealed $t=0$ exterior; by peak compression (`t = 56`), the exterior ring has annealed into its own local basin and resists post-peak nucleation.

---

## 2. Pre-Inspection Predictions vs. Audit Findings

Before opening Codex's Phase 4B/4C/4D files, predictions and falsifiers were sealed in `PRE_INSPECTION_PREDICTION.md`:

| Pre-Inspection Claim | Outcome Against Audit & Experiment |
| :--- | :--- |
| **Schedule memory vs. initial-state bit:** Compression hysteresis ($Y(B, S_1) \neq Y(B, S_2)$) must be separated from initial-state recovery ($Y(1, S) \neq Y(0, S)$). | **Confirmed.** In Phase 4D `fresh.py`, random-core 600-cell yield varied by schedule (`5/12` flat, `8/12` gradual, `3/12` abrupt) with no tracked initial bit. In Phase 4E `ramp_both` vs. `disconnected`, compression shifts exterior mean overlap by `2.77e-4` and breaks `4/24` equilibrium 600-cell cores into `3+2` (`mean Δshell = 0.0302`). |
| **Scalar mismatch ("hot vs. cold core") counterexplanation:** Any $O(4)$-distinct 5-module attractors (`600-cell` vs. `3+2`) have unequal internal overlap scores, confounding bit recovery with 1D agitation amplitude. | **Confirmed.** Only the chiral 600-cell enantiomer pair ($B=0$: right-shared $2T$, $A^m H$; $B=1$: left-shared $2T$, $H\bar{A}^m$) achieves both exact $K_5$ stationarity (`||grad|| = 3.2e-17`) and exact equality of internal overlap score (`|Δscore| = 1.4e-17`) and 120-point Gram spectrum. |
| **Core contraction at peak compression:** Predicted strong compression would merge/erase core bit $B$ inside final core geometry. | **Falsified for Phase 4D's load regime.** Peak load (`L=19, d=1`) breaks exact $36^\circ$ angles (`0/24` 600-cells at `t = 56`) but leaves core chiral hemisphere intact (`23/24` at `t = 56`, `24/24` at `t = 192`). |
| **Paired divergence vs. new-background decoding & early-exposure dominance:** Predicted `12/12` paired exterior trajectory scrambling without pure dot-product decodability, and predicted any surviving exterior bit would trace to early pre-peak exposure. | **Confirmed.** Paired exterior $O(4)$ angle spectra diverge to between-environment scale in `12/12` environments while pure-$O(4)$ population decoding is `12/24` ($50.0\%$); $SO(4)$ exterior decoding collapses from `18/24`–`22/24` to non-significant `14/24`–`16/24` once `t = 1..56` exposure is removed. |

---

## 3. Primary Pre-Registered Experiment (`seeds 700..711`, $N = 12$ Environments, $72$ Trials)

Protocol sealed in `PREREGISTRATION.md` prior to execution. In each environment $e \in \{0,\dots,11\}$ (`seed = 700 + e`), $B=0$ (`[left=2, right=24]` 600-cell) and $B=1$ (`[left=24, right=2]` 600-cell) share the exact same random common $SO(4)$ frame $(u_e, v_e)$, core slot permutation $\pi_e \in S_5$, 19-module random exterior $P_{\text{ext}}(0)$, exterior ring permutation, $6\times 6$ orthonormal tangent bases, 192 full-system update permutations, and step-reset sweeps (`1, 19, 37, 77, 95, 113`).

- **Leakage Control (`disconnected`, 24 runs):** Cross-edges severed ($L_{\text{cross}} \equiv 0$) under identical 24-module loop and narrowing schedule. **Result:** `max |p_ext(B=1) - p_ext(B=0)| = 0.0` across `12/12` environments at all checkpoints; empirical null exterior decoding $= 12.0/24$ (`50.0%`, $p = 1.0000$).

### Primary Channel Summary (`trials.csv`, `analysis_summary.json`)

| Arm & Readout Channel | Mean Paired $\Delta(B_1 - B_0)$ ($n=12$) | Paired Sign Split (`- / +`) & Exact $p$ | Fixed Witness (`sign(χ)`) Acc ($n=24$) & Exact $p$ | Held-Out LOEO 1D Acc ($n=24$) & Exact $p$ | Pre-Registered Verdict |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `ramp_both` **Core Peak** (`core_chi_56`) | `-0.0973` | `11 / 1` ($p = 0.0010$) | **`23/24` (`95.8%`)**, $p = 0.0010$ | **`23/24` (`95.8%`)**, $p = 0.0010$ | **Bit not erased at peak** |
| `ramp_both` **Core Final** (`core_chi_192`) | `-0.2595` | `12 / 0` ($p = 0.0005$) | **`24/24` (`100.0%`)**, $p = 0.0005$ | **`24/24` (`100.0%`)**, $p = 0.0005$ | **Decodable (`20/24` 600-cell, `4/24` 3+2)** |
| `ramp_both` **Boundary Early** (`t = 1..36`) | `-0.0602` | `12 / 0` ($p = 0.0005$) | **`21/24` (`87.5%`)**, $p = 0.0039$ | **`22/24` (`91.7%`)**, $p = 0.0020$ | **Strong early direct exposure** |
| `ramp_both` **Boundary Peak** (`t = 37..76`) | `-0.0854` | `11 / 1` ($p = 0.0010$) | **`22/24` (`91.7%`)**, $p = 0.0020$ | **`21/24` (`87.5%`)**, $p = 0.0117$ | **Sustained boundary trace** |
| `ramp_both` **Boundary Late** (`t = 77..112`) | `-0.1017` | `12 / 0` ($p = 0.0005$) | **`22/24` (`91.7%`)**, $p = 0.0020$ | **`21/24` (`87.5%`)**, $p = 0.0039$ | **Sustained boundary trace** |
| `ramp_both` **Exterior Final** (`ext_chi_192`) | `-0.0665` | `9 / 3` ($p = 0.0225$) | `15/24` (`62.5%`), $p = 0.5078$ | `17/24` (`70.8%`), $p = 0.1797$ | **Paired diff YES; fixed witness NO** |
| `ramp_both` **Exterior Ring** (`ext_ring_chi_192`) | `-0.0526` | `9 / 3` ($p = 0.0181$) | `16/24` (`66.7%`), $p = 0.2891$ | `19/24` (`79.2%`), $p = 0.0391$ | **Ambiguous (skew-sensitive)** |
| `ramp_both` **Exterior $[O(4)]$ Overlap** (`ext_ov_mean_192`) | `+0.000173` | `3 / 9` ($p = 0.0171$) | *N/A ($O(4)$ even)* | `18/24` (`75.0%`), $p = 0.0312$ | **Finite-sample background artifact** |
| `late_from_peak` **Core Final** (`core_chi_192`) | `-0.1432` | `11 / 1` ($p = 0.0024$) | **`18/24` (`75.0%`)**, $p = 0.0312$ | **`18/24` (`75.0%`)**, $p = 0.0312$ | **Degraded (`3/18` 600-cells flipped hand)** |
| `late_from_peak` **Boundary Late** (`t = 77..112`) | `-0.0502` | `11 / 1` ($p = 0.0015$) | `16/24` (`66.7%`), $p = 0.1250$ | `17/24` (`70.8%`), $p = 0.0625$ | **Ambiguous without early exposure** |
| `late_from_peak` **Exterior Final** (`ext_chi_192`) | `-0.0328` | `9 / 3` ($p = 0.0376$) | **`14/24` (`58.3%`)**, $p = 0.6250$ | **`14/24` (`58.3%`)**, $p = 0.4351$ | **Negative (late recovery fails)** |

*Multivariate ridge-LOEO checks (`analysis_summary.json`):* `ramp_both` exterior 4-feature $SO(4)$: `18/24` ($75.0\%$, $p = 0.0483$, cluster-boot 95% CI `[54.2%, 91.7%]`); `late_from_peak` exterior 4-feature $SO(4)$: `14/24` ($58.3\%$, $p = 0.3433$, CI `[41.7%, 75.0%]`); `disconnected` empirical null control: `12/24` ($50.0\%$, $p = 1.0000$); balanced alternating-swap null control: `13/24` ($54.2\%$, $p = 0.4814$).

---

## 4. Design Flaws Identified & Mirror-Balanced Discriminating Alternative (`seeds 720..725` + Mirrors, $96$ Trials)

Two structural confounds emerged from auditing the primary data:
1. **Finite-sample background chirality skew:** Although the dynamics is exactly $O(4)$-mirror equivariant (verified to `1.19e-11` over 192 sweeps), 8 of the 12 unpaired exteriors (`700..711`) drifted right-handed even when disconnected (`mean ext_chi_192 = +0.0156`). Right-handed $B=0$ co-crystallized those backgrounds into `[2, 24]` in `8/12` runs vs. `2/12` `[24, 2]` for $B=1$, shifting mean scalar overlap (`0.02846` vs. `0.02863`) and allowing pure-$O(4)$ `ext_ov_mean_192` to score `18/24` in LOEO while depressing zero-parameter `sign(ext_chi_192)` to `15/24`.
2. **Peak $d = 1$ kinematic locking:** In `ramp_both`, setting $d = 1$ during peak contact ($L = 19$) froze core turns and throttled core–exterior chiral coupling.

We therefore ran one bounded 12-environment discriminating alternative (`run_alternative.py`: 6 fresh seeds `720..725` paired with their 6 exact $O(4)$-reflected environments `720M..725M`; disconnected background bias $= 3.33 \times 10^{-16}$; evaluated with Leave-One-Mirror-Pair-Out, `LOMPO`, holding out entire mirror quartets of 4 runs across 6 folds $= 24$ single-run predictions):

| Mirror-Balanced Arm ($N = 12$ envs, $24$ runs/arm) | Core `t=56` Fixed / LOMPO | Core `t=192` Fixed / LOMPO (`600-cell`, `kept`) | Exterior `ext_chi_192` Fixed / LOMPO | Exterior `ext_ring_chi_192` Fixed / LOMPO | Exterior Pure-$[O(4)]$ `ext_ov_mean_192` LOMPO | Boundary Early / Late Fixed |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`ramp_both`** ($d: 6 \to 1 \to 6$) | `24/24` ($p=0.0005$) | `22/24` ($p=0.0020$) (`22/24`, `20/22`) | **`18/24` (`75.0%`)** ($p=0.0312$) | **`20/24` (`83.3%`)** ($p=0.0078$) | **`12/24` (`50.0%`)** ($p=0.6543$) | `24/24` / `22/24` |
| **`ramp_contacts`** (unfrozen $d \equiv 6$) | `22/24` ($p=0.0020$) | `22/24` ($p=0.0020$) (`24/24`, `22/24`) | **`22/24` (`91.7%`)** ($p=0.0020$) | **`20/24` (`83.3%`)** ($p=0.0078$) | **`12/24` (`50.0%`)** ($p=0.7500$) | `22/24` / `22/24` |
| **`late_contacts`** (swap unexposed ext at `t=56`, $d \equiv 6$) | `22/24` ($p=0.0020$) | `22/24` ($p=0.0020$) (`18/24`, `16/18`) | **`16/24` (`66.7%`)** ($p=0.1250$, **NS**) | **`16/24` (`66.7%`)** ($p=0.1250$, **NS**) | **`12/24` (`50.0%`)** ($p=0.6250$) | `12/24` / `22/24` |

This resolves every ambiguity:
- **Spurious $O(4)$ decoding vanishes (`18/24` $\to$ `12/24 = 50.0%`, $\Delta = 0.000000$)** once background chirality skew is balanced.
- **Unfrozen contact compression (`ramp_contacts`)** still fails to erase the core bit (`22/24` kept; `2/24` overwritten by strongly opposing exteriors) and transfers $SO(4)$ chirality strongly during early nucleation (`22/24` post-release exterior).
- **Late recovery after wiping early exposure (`late_contacts`) still fails statistical significance (`16/24`, $p = 0.1250$; paired sign-flip $p = 0.0884$)** even without $d=1$ freezing.

---

## 5. Verification & File Manifest

All files reside strictly under `C:\Users\blaur\projects\theory\projects\ops-antigravity\research\lco_phase4e_information\` (upstream `rcf/`, `rcmt/`, and `projects/ops-codex/` verified untouched):

- `PRE_INSPECTION_PREDICTION.md` — Pre-inspection predictions, falsifiers, and counterexplanations.
- `PREREGISTRATION.md` — Sealed experimental design, readouts, and decision rules.
- `model_dynamics.py` — Self-contained single-thread 24-module dynamics & $SO(4)$/$O(4)$/relabel-invariant readouts.
- `run_experiment.py` — Primary 12-environment (`700..711`) paired runner (`72` trials).
- `analyze_results.py` — Exact $2^{12} = 4,096$ permutation tests, LOEO decoders, null controls, and bootstrap CIs.
- `run_alternative.py` — Mirror-balanced 12-environment (`720..725` + mirrors) discriminating check (`96` trials).
- `verify.py` & `verification_report.json` — Automated verification (`status: PASS`: single-thread `MKL=1`/`OpenMP=1`, `0.0` diff vs. Codex 4B `free.py`, `< 1e-12` $SO(4)$/relabel invariance, `0.0` disconnected exterior leakage, `< 6.4e-15` rigidity residual, `0.0` deterministic replay diff).
- `trials.csv` (`72` rows), `boundary_traces.csv` (`6,720` sweep records), `snapshots.npz`, `run_metadata.json`, `analysis_summary.json` — Primary per-trial and per-sweep data.
- `alternative_trials.csv` (`96` rows), `alternative_summary.json` — Mirror-balanced alternative per-trial data and summary.
- `CODEX_HANDOFF.md` — Concise handoff with strongest objection and next decisive test.

### Reproduction Commands (PowerShell, 1 CPU Thread)

```powershell
$env:OPENBLAS_NUM_THREADS='1'; $env:MKL_NUM_THREADS='1'; $env:OMP_NUM_THREADS='1'
$py = 'C:\Users\blaur\anaconda3\envs\glyphnet\python.exe'
$dir = 'C:\Users\blaur\projects\theory\projects\ops-antigravity\research\lco_phase4e_information'
& $py -B "$dir\run_experiment.py"
& $py -B "$dir\analyze_results.py"
& $py -B "$dir\run_alternative.py"
& $py -B "$dir\verify.py"
```
