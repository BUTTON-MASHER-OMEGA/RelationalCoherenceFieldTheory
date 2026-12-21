# Phase 4E $\to$ Codex Handoff — Relational Information Audit

**Audit package:** `C:\Users\blaur\projects\theory\projects\ops-antigravity\research\lco_phase4e_information\`  
**Audited upstream/Codex packages (kept read-only):** `projects\ops-codex\research\lco-phase4{b-composite,c-neighborhood,d-compression}`, `rcf\modules\lco\*`, `rcf\modules\temporal-interface\local-constraint-density.md`, `rcmt\local\*`.

---

## 1. What Phase 4E Tested and Found

1. **Balanced binary core bit:** Encoded the two energy- and spectrum-identical chiral decompositions of a 5-module regular 600-cell ($B=0$: right-stabilized $u_e (A^{\pi_e(m)} H) v_e$; $B=1$: left-stabilized $u_e (H \bar{A}^{\pi_e(m)}) v_e$, `|Δscore| = 1.4e-17`, `||grad|| = 3.2e-17`) across 12 fresh environments (`seeds 700..711`, `72` primary trials) plus a 12-environment mirror-balanced check (`seeds 720..725` + exact $O(4)$ mirrors, `96` trials). Disconnected-twin exterior leakage was **`0.0`** across all checkpoints (`12/12` environments).
2. **Core "recovery" in Phase 4D is un-erased elastic retention:** At peak midpoint (`t = 56`), 600-cell matching drops to `0/24`, **but** continuous $SO(4)$/relabel-invariant core stabilizer chirality $\chi_{\text{core}}(56)$ still decodes $B$ at **`23/24` (`95.8%`, $p = 0.0010$)** (`24/24` in mirror-balanced `ramp_both`, `22/24` in unfrozen `ramp_contacts`), returning to **`24/24` (`100.0%`, $p = 0.0005$)** at `t = 192` (`20/20` recovered 600-cells and `4/4` `3+2` states kept initial chirality sign). Phase 4D's loading deformed pair angles without crossing the core's chiral watershed.
3. **Exterior readout splits sharply along two axes:**
   - *Paired perturbation vs. new-background decoding:* Pure dot-product ($O(4)$-invariant) exterior pair-angle spectra diverge to full between-environment scale in **`12/12`** matched pairs (`median L2 = 58.80°` vs. `58.49°` between environments), yet decode at **exact chance (`12/24 = 50.0%`, $p = 0.654$–$0.750$)** on mirror-balanced unseen backgrounds. (On unpaired small samples like `700..711`, an $8:4$ random background chirality drift creates a fake `18/24` pure-$O(4)$ LOEO shortcut while depressing zero-parameter `sign(ext_chi_192)` to `15/24`, $p = 0.5078$.)
   - *Early exposure vs. late recovery:* On mirror-balanced unseen backgrounds, zero-parameter $SO(4)$ exterior chirality `sign(ext_chi_192)` decodes $B$ at **`18/24` (`75.0%`, $p = 0.0312$)** under `ramp_both` (`20/24` on ring edges, $p = 0.0078$) and **`22/24` (`91.7%`, $p = 0.0020$)** under unfrozen `ramp_contacts`. **However**, swapping an unexposed `t = 56` exterior onto the compressed `t = 56` core collapses post-release exterior decoding to **`14/24` (`58.3%`, $p = 0.6250$)** in `late_from_peak` and **`16/24` (`66.7%`, $p = 0.1250$, non-significant)** even in unfrozen `late_contacts`. Exterior chiral retention is driven by **early (`t = 1..36`) pre-compression nucleation into an unannealed $t=0$ exterior**, not post-peak export.

---

## 2. Strongest Objection

**The Symmetry-and-Timing Double Bind:**
1. **Upstream LCO Inadmissibility of the Only Balanced Bit ($O(4)$ vs. $SO(4)$):** In the 5-module rigid-24-cell toy, non-chiral ($O(4)$-distinct) basins (`600-cell` vs. `3+2`) have unequal internal overlap scores, confounding bit recovery with scalar agitation ("hot vs. cold core"). The *only* energy-balanced equilibrium bit is $SO(4)$ stabilizer handedness (`[2, 24]` vs. `[24, 2]`). Yet upstream LCO (`rcf/modules/lco/lco-primitives.md` §4) permits **only unit-vector dot products**, which are $O(4)$-reflection-invariant. Under pure dot-product observables, unseen-background exterior decoding of an enantiomer bit is mathematically bounded at **$50.0\%$** (`12/24` empirically once background skew is mirror-balanced); recovering it (`18/24`–`22/24`) requires an $SO(4)$ orientation/quaternion-product witness that upstream LCO forbids.
2. **Pre-Compression Nucleation into an Unannealed Exterior:** Even granting $SO(4)$ chiral readouts, the apparent post-release exterior memory is not information surviving *through* core compression: (a) the core bit itself was never erased at peak pressure (`22/24`–`24/24` intact at `t = 56`), and (b) coupling starts at `t = 1` against a hot, unrelaxed Gaussian exterior that easily nucleates around the initial 600-cell before peak load. Once the exterior has pre-relaxed for 56 sweeps (`late_from_peak` / `late_contacts`), post-peak contact fails to imprint a statistically reliable post-release exterior bit (`14/24`, $p = 0.6250$; `16/24`, $p = 0.1250$).

---

## 3. Next Decisive Test

Run a **Pre-Annealed, Post-Erasure Coupling Test with Explicit LCO Memory ($\gamma > 0$)** (`12` mirror-balanced environment pairs, single CPU thread):

1. **Pre-anneal the exterior before contact:** Relax the 19-module exterior on its sparse base graph for `40–60` sweeps *before* attaching core cross-edges (eliminating $t=0$ Gaussian nucleation artifacts), and always use **mirror-antithetic environment pairs** (`E_k` and `mirror(E_k)`) with mirror-pair holdout so finite-sample background chirality skew is identically zero.
2. **Verify true core bit erasure at peak before testing release:** Drive compression strong/long enough (or with non-commuting multi-stage contact schedules) that held-out **core** decoding at peak midpoint drops into the null band (`<= 14/24`, $p > 0.25$). Until peak core decoding is actually erased, post-release core order measures intra-basin elasticity, not information recovery through compression.
3. **Test upstream LCO memory ($\gamma \in \{0, 0.25, 0.75\}$) on an energy-matched $O(4)$-distinguishable graph motif:** Introduce explicit per-module LCO directional memory anchors $H_{\text{mem}}$ (`lco-memory.md`) and encode a genuinely dot-product-visible ($O(4)$-invariant) yet energy-balanced relational distinction (e.g., two non-isomorphic but degree- and overlap-matched sub-clique attachment topologies on an 8- or 12-module core) to test whether $\gamma$-weighted LCO memory enables true post-peak exterior retention without relying on upstream-prohibited quaternionic handedness.
