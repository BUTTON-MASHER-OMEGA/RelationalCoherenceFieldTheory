# Upstream Contract Inventory — LCO Phase 2

## 1. Repository Revisions Inspected

All authoritative upstream repositories and prior research artifacts were inspected read-only and verified clean (`git status --porcelain` empty):

| Repository / Package | Path | Git Commit SHA / Status |
| :--- | :--- | :--- |
| Upstream RCF (workspace checkout) | `C:\Users\blaur\OneDrive\Desktop\theory\rcf` | `c419353214ee83d83376747064912544aee257b9` (clean) |
| Upstream RCMT (workspace checkout) | `C:\Users\blaur\OneDrive\Desktop\theory\rcmt` | `842669de01485ab018bbc910939cdb910939cdb` / `842669de01485ab018bbc910939cdb988ae3f6df` (clean) |
| Upstream RCF (projects mirror) | `C:\Users\blaur\projects\theory\rcf` | `57af06b5ac7c73b66839f70ebba3293399a1c880` (clean) |
| Upstream RCMT (projects mirror) | `C:\Users\blaur\projects\theory\rcmt` | `666ed97aaa1d11f82d0a9881e99bb0c9cae2d225` (clean) |
| LCO Phase 1 Foundations | `research/lco_phase1_foundations` | Frozen 33-file audited package (untouched) |
| Independent Codex Audit | `ops-codex/research/lco-phase1-independent-audit` | Read-only reference audit (untouched) |

No upstream RCF or RCMT contract, module, or prior phase directory was modified during Phase 2.

---

## 2. Mandatory Architectural Invariants Preserved in Phase 2

1. **Relational Primacy (`rcf/docs/core/01_relational_primacy.md`, `rcf/docs/core/02_relational_events.md`):**
   - No background space, global coordinate frame, or ambient metric is assumed.
   - All observables are functions of vertex directional modes $m_v \in S^{d-1}$, reciprocal orthogonal edge transports $U_{vu} = U_{uv}^\mathsf{T} \in O(d)$, and optional site-local historical memory records $(h_v \in S^{d-1}, \gamma_v)$.
2. **Bounded Local Evaluation & Candidate-Relative Admissibility (`rcf/docs/lco/01_lco_core.md`, `rcmt/docs/lco/03_local_admissibility.md`):**
   - Proposal admissibility depends strictly on bounded local read sets around the initiating/affected footprint.
   - There is **no global chooser** and **no global mismatch minimization requirement**.
3. **Frame Covariance (`rcf/docs/lco/01_lco_core.md`):**
   - Under arbitrary site-local orthogonal gauge transformations $m_v \mapsto Q_v m_v$, $h_v \mapsto Q_v h_v$, $U_{vu} \mapsto Q_v U_{vu} Q_u^\mathsf{T}$ ($Q_v \in O(d)$), every edge mismatch $\ell_e = 1 - m_v^\mathsf{T} U_{vu} m_u$, memory mismatch $\ell_{\mathrm{mem}}(v) = \gamma_v(1 - m_v^\mathsf{T} h_v)$, dispersion term, and admissibility decision is invariant to machine precision.
   - Pure local gauge transformations satisfy $B = R = 0$ and are never misclassified as causal propagation.
4. **Atomic Commit Semantics & Architectural Separation (`rcf/docs/core/02_relational_events.md`):**
   - Proposal generation (`OpportunityInstruction`), frozen candidate evaluation (`ProposedEventEvaluator`), admissibility decision (`AcceptanceProfile`), scheduling, and atomic state mutation (`AtomicEventCommitter` / `commit_proposal_atomic`) are strictly separated.
   - Invalid proposals fail evaluation cleanly (`admissible=False`) without mutating state; every proposal with `admissible=True` is guaranteed committable without runtime exceptions.
5. **Explicit Separation of Relational Mismatch, Dispersion, and Historical Memory (`rcmt/docs/lco/02_relational_memory_and_gamma.md`):**
   - Single-counted resolved relational mismatch $\ell_e$, resolved benefit $B = \sum_e \max(0, -\Delta \ell_e)$, generated mismatch $R = \sum_e \max(0, \Delta \ell_e)$, net change $\Delta L = R - B$, memory terms $\ell_{\mathrm{mem}}(v)$, and dispersion terms remain separately observable at every event and region.
   - Upstream bounded memory $\gamma_v \in [0, 1]$ is enforced whenever `strict_upstream_gamma_bounds=True` (the default across all Phase 2 experiments).
   - $B=0$ events remain potentially admissible unless explicitly excluded by profile `P4_P1_and_B_positive`.

---

## 3. Scope Boundaries Enforced in Phase 2

All Phase 2 experiments operate strictly on **fixed finite graphs** without:
- Relation recruitment, edge birth/deletion, variable adjacency, or constraint-capacity laws;
- Specific polytopes or parent geometries (`600-cell`, `120-cell`, `24-cell`, `X15`, `X40`, Hopf fibration);
- Particle, SMG, gauge-boson, mass, energy, time, or cosmological expansion interpretations.
