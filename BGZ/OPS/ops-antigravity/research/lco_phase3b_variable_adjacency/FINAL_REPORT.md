# LCO Phase 3B Final Research Report
## Bounded Variable-Adjacency Formation, Retention, and Rotational Disturbance

---

## 1. Executive Answer to the Phase 3B Question

**Question:** *Can local formation, retention, and elimination produce organizational differences that survive a matched rotational disturbance?*

**Answer:** **Yes — conditionally and reproducibly within the bounded finite-graph regime ($N = 12$ in $\mathbb{R}^3$), without requiring global objectives, preferred geometric targets, or continuous/metric shortcuts.**

Across `96` preregistered Stage-I formation runs (`sparse_start` $|E_0|=14$ and `dense_start` $|E_0|=24$, crossed with exact degree-matched Maslov-Sneppen rewired twins, `tight_modes` vs `loose_modes`, and four memory regimes) and `384` matched Stage-II trajectories (`100^\circ` forward boundary turn $\to$ reverse turn to `0^\circ` $\to$ `4`-period recovery hold):

1. **Isolated Causal Effect of Endogenous Topology (`Frozen_PostForm_Driven` vs `Twin_InitFixed_Driven`):**
   When Stage-II adjacency is frozen on **both** branches so Stage-II dynamics are 100% identical fixed-graph `R2` refinements under the exact same $100^\circ$ boundary drive, neighborhoods whose adjacency was formed and pruned during Stage I (`Frozen_PostForm_Driven`) recover to **`4.26x` lower loss-penalized mismatch** (`0.004041` vs `0.017203`), **`2.47x` lower peak-drive mismatch** at $100^\circ$ (`0.011611` vs `0.028698`), **`2.74x` higher algebraic connectivity $\lambda_2$** (`2.2973` vs `0.8374`), and **`30.1%` lower internal tree-pulled-back Gram distortion** (`0.027252` vs `0.038959`) than initial-graph fixed twins (`Twin_InitFixed_Driven`) that underwent the exact same Stage-I mode/transport refinement budget without topology changes.
2. **Strongest Regime Separation (`sparse_start` + Competing `loose_modes` Domains & Random Fixed Anchors):**
   In sparse graphs initialized with competing directional domains (`sparse | orig | loose_modes`), Stage-I variable adjacency eliminates frustrated cross-domain bridges (`2.67` eliminations/run) while closing compatible two-hop wedges (`18.33` births/run), cutting post-disturbance mismatch by **`10.9x` to `12.9x`** (`0.003347–0.007692` vs `0.047227–0.056458` on `Twin_InitFixed_Driven`). Under opposing independent random anchors (`sparse | orig | tight_modes | fixed_random`), Stage-I wedge reinforcement reduces Stage-II internal Gram distortion by **`5.30x`** (`0.002923` vs `0.015491`).
3. **Honest Non-Teleological Survivor Taxonomy (`0 / 96` Exact Polyhedra):**
   Applying strict exact graph-isomorphism criteria (`nx.is_isomorphic` against $K_4$, $K_{2,2,2}$, $Q_3$, cuboctahedron $L(Q_3)$, and icosahedron, verified with degree-matched negative controls), **`96 / 96` baseline survivors are ordinary `dense_irregular_core` graphs and `0 / 96` are exact polyhedral skeletons**. Organizational persistence under rotational disturbance emerges from higher algebraic connectivity ($\lambda_2$) and selective bridge pruning—**not** from spontaneous crystallization into Platonic or Archimedean polyhedra.

---

## 2. Strict Separation: Rules Put Into the Experiment vs. Emergent Trajectory Outcomes

### 2.1 Rules Explicitly Put Into the Experiment (Experimental Defaults, Not Production Law)
- **Write-Derived Participant Veto (`R2`):** Mode writes bind $\{v\}$; transport writes bind $\{u, v\}$; connected two-write moves bind $V_{\mathrm{write}} \cup \operatorname{endpoints}(E_{\mathrm{write}})$ with strict tolerance $\tau = 10^{-10}$. Passive 1-hop neighbors do not hold veto power and may absorb mismatch.
- **Strict Separation of Topology Events from Refinement:** Every `EXAMINE_ELIMINATE` and `BIRTH_WEDGE` step commits as its own atomic event, never bundled with mode or transport updates.
- **Local Open-Wedge Encounter & Path-Composed $O(d)$ Transport:** Absent edges are proposed solely across locally sampled two-hop open wedges $u \to v^* \to w$ ($v^* \in M(u, w)$ sampled in creation-slot order without vertex-label sorting), initialized with $U_{w \leftarrow u}^{\mathrm{init}} = U_{w \leftarrow v^*}(e_2)\, U_{v^* \leftarrow u}(e_1) \in O(3)$.
- **Bilateral Slot Capacity & Hysteretic Thresholds:** Integer slot budgets $\kappa(v)$ are assigned independently of mode alignment and $\gamma$; birth requires spare slots at both endpoints, `{u, w}` absent from `eliminated_pairs` (`forbid_rebirth=True`), and $\ell_{\mathrm{prosp}}(u, w) < \theta_{\mathrm{birth}} = 0.25$; elimination requires $\ell_e > \theta_{\mathrm{elim}} = 0.75$ across $K_{\mathrm{persist}} = 2$ consecutive explicit examinations (unevaluated edges accrue zero examinations).

### 2.2 Emergent Trajectory Outcomes (Not Programmed Into Runtime Decisions)
- **Endogenous Domain Filtering + Triadic Reinforcement:** In multi-domain `loose_modes` runs, central sign flips ($U \mapsto -U$) can accommodate antipodal pairs ($180^\circ$) but **cannot** accommodate orthogonal cross-domain bridges ($\sim 85^\circ\text{–}95^\circ$, where $1 \mp \cos\theta > 0.75$ for both signs). Those transverse bridges persist above $\theta_{\mathrm{elim}}$ across consecutive examinations and are selectively eliminated, freeing endpoint slots that are subsequently claimed by low-mismatch intra-domain wedges.
- **Collective Rotational Tracking vs. Internal Shear Resistance:** During the $100^\circ$ Stage-II turn (`P1..P4`), post-formation variable-adjacency cores distribute boundary torque across dense triangulated 2-cores ($\lambda_2 \approx 1.18\text{–}3.63$), rotating more coherently as a collective unit (`Gram RMS = 0.0282`) while `Twin_InitFixed_Driven` ($\lambda_2 \approx 0.26\text{–}1.53$) shears along sparse cut-edges (`Gram RMS = 0.0390`, recovery mismatch `0.0172`).
- **Conditional Emergence (and Collapse) of Coherence–Degree Correlation:** Positive vertex degree–coherence correlation (`r = +0.405` at `moderate_cap`, `+0.517` at `ample_cap`) is **not** an unconditional law; it is a joint consequence of coherence-gated wedge admission and spare slot capacity, collapsing to `r = +0.002` under `tight_cap` and `r = +0.058` under random `heterogeneous_independent` vertex capacities.

---

## 3. Preflight Integrity & Non-Flat Multipath Verification

All five preflight suites (`lco_p3b_core/preflight.py`, `tests/test_preflight_phase3b.py`) passed prior to running ensemble trajectories:
1. **Phase 3A Fixed-Adjacency Reference:** Exact reproduction of `BW3` (`-0.140625` enabled / `+0.078125` skipped, `P2 = +0.78125`), `SW1` single-transport `R1` vs `R2` divergence, `CW1a` `D1`-irreducible two-mode barrier, and near-dependent $O(3)$ witness reconstruction (`6.66e-16` at $\varepsilon = 1.01 \times 10^{-8}$).
2. **Non-Flat Multipath Wedge Carrier & $O(3)$ Gauge Covariance:** On a 4-vertex open-wedge diamond $(u, v_1, v_2, w)$ with non-trivial loop holonomy $\|H - I_3\|_F = 2.0$, mediator $v_1$ yields $\ell_{\mathrm{prosp}} = 0.034074 < 0.25$ (**admitted**) whereas mediator $v_2$ yields $\ell_{\mathrm{prosp}} = 0.741181 \ge 0.25$ (**rejected**), with `< 6.7e-16` mismatch drift and `< 1.2e-15` post-birth frame-equivalence witness error across 12 random site-local $O(3)$ transformations (including improper reflections).
3. **Bijective Relabeling & Permuted-Storage Schedule Covariance:** Bit-identical `canonical_sha256` digests and cycle counters across multi-cycle formation/elimination/EMA trajectories under arbitrary non-monotonic vertex/edge relabelings and mapped schedules.
4. **Capacity Saturation, Persistence Reset, Rollback, & Rebirth Gate:** Verified slot-saturation blocking, `5/5` pre-mutation exception rollbacks, zero examination accrual on uninspected edges, counter reset upon intermediate accommodation, slot release upon elimination enabling subsequent wedge birth, and `eliminated_pairs` blocking rebirth.
5. **Deterministic Ledger Replay:** `16 / 16` full main-ensemble episodes (`16,143` atomic events in `results/phase3b_replayable_ledger.jsonl.gz`) replay from initial snapshots to bit-identical final `canonical_sha256` hashes.

---

## 4. What Changes with Policy, Granularity, Order, Capacity, and Thresholds

1. **Participant Veto (`R2`) vs. Participant Sum (`R1`) & `BirthR2Gate` (`Decision 1`):**
   - On single-mode refinements, `R1` and `R2` are identical (`|V_nat| = 1`). On connected two-write moves (`|V_nat| = 2`), `R1` and `R2` diverge **`2,393` times** across `12` matched runs: `R1` cross-subsidy accepts `+70.5%` more joint moves (`4,572` vs `2,682`), inflating apparent `D1` irreducibility (`42.9%` vs `18.8%`) while degrading internal Gram preservation under `adaptive_ema` (`2.0x–2.4x` higher Gram RMS).
   - Adding an `R2` score-descent gate to wedge birth (`R2_plus_BirthR2Gate`) trims Stage-I births by `24.4%` (`11.33` vs `15.00`) while maintaining `1.000` retention and `0.002388` recovery mismatch.
2. **Proposal Resolution & `D1` Two-Write Decomposition (`Decision 2`):**
   - Relaxing `B_coarse` ($\alpha \in \{0.50, 1.0\}$) to exact coarse arrest traps **`7 / 12` (`58.3%`)** states where `10–42` fine moves in `B_default` remain strictly admissible, and prevents Stage-I bridge pruning (`0.00` eliminations vs `1.25`).
   - Testing both constituent orders ($A \to B$ and $B \to A$) with live EMA updates shows that **`81.25%`** (`2,179 / 2,682`) of `R2`-accepted connected two-write moves decompose sequentially; **`18.75%`** (`503 / 2,682`) are genuinely `D1_irreducible` relative to the constituent bank.
3. **Thresholds, Persistence, Rebirth, Opportunity Order, & Attrition/Dissolution Boundary (`Decision 3`):**
   - Across $\theta_{\mathrm{birth}} \in \{0.15, 0.25, 0.40\}$, $\theta_{\mathrm{elim}} \in \{0.55, 0.75, 1.00\}$, $K_{\mathrm{persist}} \in \{1, 2, 3\}$, `forbid_rebirth` $\in \{\text{True}, \text{False}\}$, and reversed opportunity order, quantitative edge counts shift smoothly (`25.25` to `35.50` post-form edges; reversed schedule yields `34.75` vs `32.00` edges and `0.004474` vs `0.003559` mismatch), while the organizational survival advantage over `Twin_InitFixed_Driven` holds in **every** bracket.
   - Pushing thresholds into an **attrition/stress regime** ($\theta_{\mathrm{birth}}=0.05, \theta_{\mathrm{elim}}=0.18, K_{\mathrm{persist}}=1$, opposing random anchors $\gamma=0.90$, `tight_cap`) causes eliminations to exceed births (`10.0` vs `8.5`), exhausts `100%` of birth candidates, and induces Stage-II edge loss (`retention = 0.9603`), where `loss_penalized_registered_mismatch` (`0.041601`) properly penalizes lost edges relative to unpenalized `live_mean_mismatch` (`0.035844`). Similarly, unit-verified multi-edge pruning (`test_lost_edge_denominator_prevents_dissolution_masquerade`) confirms that a dissolved region (`|V_LCC| < 3`) with `live_mean_mismatch = 0.0` is penalized at `0.5625` and retained as `dissolved`.

---

## 5. Scope Limitations & Stop Boundary

- All parameters ($\theta_{\mathrm{birth}}, \theta_{\mathrm{elim}}, K_{\mathrm{persist}}, \kappa(v)$, `R2`, `B_default`) are **bounded experimental defaults** evaluated on $N = 12$ simple graphs in $\mathbb{R}^3$, not canonical upstream RCF/RCMT axioms or a production LCO specification.
- Results establish only that local open-wedge formation, slot-bounded retention, and persistent mismatch elimination can create durable organizational differences under matched rotational disturbances; they do **not** establish spontaneous polyhedral symmetry selection, physical particle realizations, or cosmological claims.
