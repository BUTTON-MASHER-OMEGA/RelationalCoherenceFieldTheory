# Proposal Grammar and Competition — Experiment D

## 1. Experimental Design (`lco_p3_core/experiments_de.py`)

Experiment D crosses **five proposal grammars** (`G1–G5`), **six acceptance policies** (`R1, R2, P2, P3, P5, R5`), **three schedule orderings** (`original_first`, `accommodation_first`, `shuffled`), and **three memory regimes** (`none`, `initial_gamma05`, `tension135_gamma075`) across `270` matched commit/skip runs on the verified `32`-vertex, `31`-edge `BW3` carrier (`results/experiment_de_summary.json`, `figures/fig2_proposal_grammar_vs_admissibility.png`).

- `G1_restricted_original`: Only spine guide-copy proposals (`s_k -> +e_1`).
- `G2_neighbor_mix_coarse`: `NEIGHBOR_MIX` ($\alpha \in \{0.5, 1.0\}$) on all spine and negative-pad edges.
- `G3_resultant_plus_guide`: `G1` plus `RESULTANT_MIX` ($\alpha \in \{0.5, 1.0\}$) on spine and pad vertices.
- `G4_fine_angular_neighbor`: `NEIGHBOR_MIX` at $\alpha \in \{0.10, 0.25, 0.50, 0.75\}$ plus `G1`.
- `G5_supported_joint_proposals`: `G1` plus bilateral `TWO_MODE` `(s_k, s_k_neg) -> guide` and `JOINT_MODE_TRANSPORT` pad-flip proposals.

---

## 2. Headline Factorial Results (`memory = none`)

| Grammar | Policy | Order | Max Shell `C` | Seed-Dep Excess (`C - S`) | Final $L_C$ (Pre-Seed $17.0$) | Mechanism |
| :--- | :--- | :--- | :---: | :---: | :---: | :--- |
| `G1` | `R1` / `R2` | Orig / Accom | $4$ | **$+4$** | **$22.0000$** | Full 4-stage net-amplifying cascade |
| `G1` | `P2_complete_B1` | Orig / Accom | $0$ | **$0$** | $18.0000$ | Downstream stages blocked by passive pads |
| `G2` | `R1` | Orig-First | $4$ | $0$ | $10.2509$ | Negative pads & midpoint mixes accommodate both `C` & `S` |
| `G2` | `R1` | Accom-First | $4$ | $0$ | $9.9454$ | Pre-threshold pad relaxation absorbs frustration |
| `G3` | `R1` | Accom-First | $4$ | $0$ | $8.9886$ | Local resultants settle spine without amplification |
| `G4` | `R1` | Orig-First | $4$ | $0$ | $17.9523$ | Fine steps relax both branches below $22.0$ |
| `G5` | `P2_complete_B1` | Orig-First | $4$ | $0$ | $12.7864$ | Joint mode+transport unlocks `P2` pad resolution |

### Memory Interaction Findings
- **Initial anchors ($\gamma = 0.5, h_v = m_v(0)$):** Under `G1` + `R1`, `seed_dependent_shell_excess` remains **$+4$** ($L_C = 22.0$), confirming analytically and computationally that initial $\gamma = 0.5$ anchors do **not** suppress the `BW3` cascade.
- **Prepared $135^\circ$ spine tension ($\gamma = 0.75$):** Under `G1` + `P5_initiating_mean`, `seed_dependent_shell_excess == +4` (genuine seed-dependent cascade without dispersion). Under `G1` + `R1`, `max_outward_shell_C == 4` **and** `max_outward_shell_S == 4` (`seed_dependent_shell_excess == 0`), proving that prepared memory tension alone drives all four stages independently of the seed.

---

## 3. Grammar $\times$ Scope Interaction on Generalized Threshold Cells & 64-Sequence Domain

1. **84-Cell Generalized Right-Angle Grid ($p \in 0\dots 6, q \in 0\dots 3, g \in 1\dots 3$):**
   - Under `G1` single-mode writes: `R1` enables $11$ cells ($5$ net-generating), whereas `P2_complete_B1` enables $18$ net-resolving cells and **`0` net-generating cells**.
   - Expanding the proposal grammar to `G5` (`TWO_MODE` `(focal, q_0) -> guide`) under the **exact same `P2_complete_B1` policy** enables $9$ cells including **$1$ net-generating cell**, proving an irreducible **interaction between proposal grammar and acceptance scope**.
2. **Exhaustive 64-Sequence Three-Opportunity Domain on 1-Stage `BW3`:**
   - Under `R1` and `R2`: only $16/64$ sequences ($25\%$) contain a seed-enabled outward generation event, only $1/64$ ($1.56\%$) ends net-amplified above post-seed $L$, and $40/64$ (`R1`) / $46/64$ (`R2`) are net-accommodating.
   - Under `P3_total_relational` and `R5_complete_affected_veto_B1`: $0/64$ sequences produce seed-enabled outward generation.
   - **Conclusion:** Multi-hop mismatch amplification on fixed graphs is a **joint artifact of restricted candidate grammar, initiator/written-only evaluation scope, and amplifying-first scheduling**, not an inevitable consequence of the prepared state.
