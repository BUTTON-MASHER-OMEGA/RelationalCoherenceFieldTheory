# Event Participation & Local Evaluation Authority — Experiment A

## 1. Operational Distinction Between Event Sets

For any candidate relational transition $X \to X'$ evaluated by `ProposedEventEvaluator` (`lco_p3_core/evaluator.py`), six distinct vertex/relation sets arise:

1. **Write Footprint ($V_{\mathrm{write}}, E_{\mathrm{write}}, V_{\mathrm{mem\_write}}$):** Vertices and constraints whose stored records actually change.
2. **Natural Participants ($V_{\mathrm{nat}} = V_{\mathrm{write}} \cup V_{\mathrm{mem\_write}} \cup \operatorname{endpoints}(E_{\mathrm{write}})$):** The canonical minimal set of vertices directly bearing a state or incident-transport write.
3. **Initiating Participants ($V_{\mathrm{init}}$) & Declared Participants ($V_{\mathrm{part}}$):** Caller-supplied participation metadata (defaulting to $V_{\mathrm{nat}}$ when omitted, but demonstrably manipulable unless $V_{\mathrm{nat}} \subseteq V_{\mathrm{part}}$ is enforced).
4. **Affected Relations ($E_{\mathrm{aff}}$):** All constraints in $E_{\mathrm{write}}$ together with all constraints incident to $V_{\mathrm{write}}$.
5. **Affected Neighborhood Vertices ($V_{\mathrm{aff}}$) & Score-Changed Vertices ($V_{\Delta C} \subseteq V_{\mathrm{aff}}$):** All endpoints of $E_{\mathrm{aff}}$ (whose incident mismatch lists—and therefore `B1` / pure local scores—can change even though their own modes were not written).
6. **Evaluation Read Footprint:**
   - **1-Hop Read Set** (sufficient for `P1, P3, P4, P5, P6, R1, R2, R3, R4` when $V_{\mathrm{part}} = V_{\mathrm{nat}}$): reads modes/anchors on $V_{\mathrm{aff}}$ and transports on $E_{\mathrm{aff}}$.
   - **2-Hop Read Set** (required by `P2_complete_B1`, `R5_complete_affected_veto_B1`, `R6_score_changed_sum_B1`): must additionally read all unchanged relations incident to passive neighbors $u \in V_{\mathrm{aff}} \setminus V_{\mathrm{nat}}$ to compute their updated local means and variances.

---

## 2. Complete Local Score Vector on `BW3` Stage 1 (`results/experiment_abc_summary.json`)

Starting from matched copies of the `32`-vertex, `31`-edge `BW3` state immediately after the seed event (`s_0` at $+e_1$, focal receiver `s_1` at $+e_0$, total $L = 18.0$), `s_1` has `8` affected vertices: `s_1` ($\deg 7$), `s_0` ($\deg 7$), `s_2` ($\deg 7$), `s1_guide` ($\deg 1$), `s1_neg` ($\deg 1$), and three aligned pads `s1_pos_0, s1_pos_1, s1_pos_2` ($\deg 1$).

### Candidate `A1_original_amplifying_s1_90deg` (`s_1: +e_0 -> +e_1`)
- Single-counted relational accounting: $B = 3.0$, $R = 4.0$, $\Delta L = +1.0 > 0$.
- **Complete Per-Vertex $\Delta C_{\mathrm{B1}}$ Vector:**
  - `s_1` (written, $\deg 7$): $1.000000 \to 0.859375$ ($\Delta C_{\mathrm{B1}} = \mathbf{-0.140625}$; $\Delta \bar{\ell}_{\mathrm{rel}} = +1/7$, $\Delta \operatorname{Disp}_{\mathrm{comb}} = -0.265625$).
  - `s_0` (passive upstream, $\deg 7$): $0.937500 \to 0.859375$ ($\Delta C_{\mathrm{B1}} = \mathbf{-0.078125}$? Wait: in 4-stage `BW3`, `s_0` had `[0,0,0, 1,1,1, 0, 0]`? No: `s_0` moved to $+e_1$, so `3` `+e_0` pads = $1$, `s_1` = $1 \to 0$, `2` `-e_0` pads = $1$, `guide` = $0$, `mem` = $0$: `[1,1,1,1,1,1,0,0] -> [1,1,1,1,1,0,0,0]`, giving $\Delta C_{\mathrm{B1}}(s_0) = \mathbf{-0.078125}$!).
  - `s1_guide` (passive guide, $\deg 1$): $0.750000 \to 0.000000$ ($\Delta C_{\mathrm{B1}} = \mathbf{-0.750000}$).
  - `s1_neg` (passive frustrated pad, $\deg 1$): $2.000000 \to 0.750000$ ($\Delta C_{\mathrm{B1}} = \mathbf{-1.250000}$).
  - `s1_pos_0, s1_pos_1, s1_pos_2` (three passive $+e_0$ pads, $\deg 1$): $0.000000 \to 0.750000$ each ($\Delta C_{\mathrm{B1}} = \mathbf{+0.750000 \times 3 = +2.250000}$).
  - `s_2` (passive next-stage spine, $\deg 7$): $0.859375 \to 1.000000$ ($\Delta C_{\mathrm{B1}} = \mathbf{+0.140625}$).
- **Exact First Binding-Scope Divergence:**
  - Under `P1_initiating_B1`, `R1_natural_written_sum_B1`, and `R2_natural_written_veto_B1` (binding on $V_{\mathrm{nat}} = \{s_1\}$): scalar delta is **$-0.140625 < 0 \implies \text{ACCEPTED}$**.
  - Expanding binding authority to $V_{\mathrm{aff}}$ (`P2_complete_B1` sum): $-0.140625 - 0.078125 - 0.75 - 1.25 + 2.25 + 0.140625 = \mathbf{+0.171875 > 0 \implies \text{REJECTED}}$ (and rejected by `R5_complete_affected_veto_B1` with max passive worsening $+0.75$).

---

## 3. Comparison Across Alternative Candidates from the Same Pre-Stage-1 State

| Candidate | $B$ | $R$ | $\Delta L$ | `R1` / `P1` | `R2` Veto | `P2` Complete Sum | `R5` Complete Veto | `P3` ($\Delta L < 0$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `A1_original_amplifying_s1_90deg` | $3.0000$ | $4.0000$ | $+1.0000$ | **Accept** (`-0.1406`) | **Accept** | Reject (`+0.1719`) | Reject (`+0.7500`) | Reject |
| `A2_local_resultant_s1_33.69deg` | $1.2774$ | $0.6718$ | $-0.6056$ | **Accept** (`-0.2515`) | **Accept** | **Accept** (`-0.7810`) | Reject (`+0.0910`) | **Accept** |
| `A3_best_discrete_s1_34deg` | $1.2893$ | $0.6838$ | $-0.6055$ | **Accept** | **Accept** | **Accept** | Reject | **Accept** |
| `A4_negative_pad_s1_neg_to_e0` | $2.0000$ | $0.0000$ | $-2.0000$ | **Accept** (`-2.0000`) | **Accept** | **Accept** (`-2.4219`) | **Accept** | **Accept** |
| `A5a_small_refinement_s1_10deg` | $0.3625$ | $0.0608$ | $-0.3017$ | **Accept** | **Accept** | **Accept** | Reject | **Accept** |
| `A6_joint_s1_tilt_and_neg_flip` | $2.6713$ | $0.2861$ | $-2.3852$ | **Accept** | **Accept** | **Accept** | Reject | **Accept** |
| `A7_joint_two_mode_s1_and_s1_neg_to_e1` | $4.0000$ | $4.0000$ | $0.0000$ | **Accept** (`-2.1406`) | **Accept** | **Accept** (`-0.5781`) | Reject (`+0.7500`) | Reject |

### Key Operational Conclusions
1. **Passive-Neighbor Externalization Governs Amplification (`A1` vs. `A2`):** `A1` is accepted only when passive downstream $+e_0$ neighbors do not bind (`R1/P1/R2`); including passive neighbors in an aggregate sum (`P2`) blocks the $90^\circ$ amplifying jump while still admitting the $33.69^\circ$ local resultant (`A2`), whereas giving passive neighbors individual veto power (`R5`) blocks **every** nonzero rotation of `s_1` and admits only pure-resolution moves (`A4`).
2. **Joint Participation Flips Complete-Affected Sum (`A7` vs. `A1`):** When `s1_neg` participates jointly (`(s_1, s1_neg) -> (+e_1, +e_1)`), `s1_neg` resolves completely ($2 \to 0$, $\Delta C_{\mathrm{B1}} = -2.0$ instead of $-1.25$), turning `P2_complete_B1` from $+0.171875$ (**Reject**) into $-0.578125$ (**Accept**).
