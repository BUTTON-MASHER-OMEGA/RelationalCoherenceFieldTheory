# Comparative Acceptance Semantics — Experiment B

## 1. Exact Mathematical Specifications of Tested Policies

Phase 3 retains the six audited reference policies (`P1–P6`, plus `P3_total_with_memory`) and introduces seven explicitly labeled research policies (`R1–R6` + `R2s`) in `lco_p3_core/policies.py` (`strict_tol` $\tau = 10^{-10}$), orthogonally separating **who participates** from **how scores combine**:

| Policy ID | Binding Set | Combination Predicate | Read Hops | Metadata Needed | Beyond 1-Hop Event Star? |
| :--- | :--- | :--- | :---: | :--- | :---: |
| `P1_initiating_B1` | $V_{\mathrm{init}}$ | $\sum_{v \in V_{\mathrm{init}}} \Delta C_{\mathrm{B1}}(v) < -\tau$ | $1$ | `initiating_vertices` | No |
| `P2_complete_B1` | $V_{\mathrm{aff}}$ | $\sum_{v \in V_{\mathrm{aff}}} \Delta C_{\mathrm{B1}}(v) < -\tau$ | $2$ | None | **Yes** (2-hop) |
| `P3_total_relational` | $E_{\mathrm{aff}}$ | $\Delta L = R - B < -\tau$ | $1$ | None | No |
| `P3_total_with_memory` | $E_{\mathrm{aff}}, V_{\mathrm{aff}}$ | $\Delta L + \Delta L_{\mathrm{mem}} < -\tau$ | $1$ | None | No |
| `P4_P1_and_B_positive` | $V_{\mathrm{init}}, E_{\mathrm{aff}}$ | `P1` $\land\; (B > \tau)$ | $1$ | `initiating_vertices` | No |
| `P5_initiating_mean` | $V_{\mathrm{init}}$ | $\sum_{v \in V_{\mathrm{init}}} \Delta \bar{\ell}_{\mathrm{comb}}(v) < -\tau$ | $1$ | `initiating_vertices` | No |
| `P6_initiating_pure` | $V_{\mathrm{init}}$ | $\sum_{v \in V_{\mathrm{init}}} \Delta C_{\mathrm{pure}}(v) < -\tau$ | $1$ | `initiating_vertices` | No |
| `R1_natural_written_sum_B1` | $V_{\mathrm{nat}}$ | $\sum_{v \in V_{\mathrm{nat}}} \Delta C_{\mathrm{B1}}(v) < -\tau$ | $1$ | None (write-derived) | No |
| `R2_natural_written_veto_B1` | $V_{\mathrm{nat}}$ | $(\max_{V_{\mathrm{nat}}} \Delta C_{\mathrm{B1}} \le \tau) \land (\min_{V_{\mathrm{nat}}} \Delta C_{\mathrm{B1}} < -\tau)$ | $1$ | None (write-derived) | No |
| `R2s_natural_strict_unanimous_B1` | $V_{\mathrm{nat}}$ | $\max_{v \in V_{\mathrm{nat}}} \Delta C_{\mathrm{B1}}(v) < -\tau$ | $1$ | None (write-derived) | No |
| `R3_declared_participant_sum_B1` | $V_{\mathrm{part}}$ | $\sum_{v \in V_{\mathrm{part}}} \Delta C_{\mathrm{B1}}(v) < -\tau$ | $1$ | `declared_participants` | No (if local) |
| `R4_declared_participant_veto_B1` | $V_{\mathrm{part}}$ | $(\max_{V_{\mathrm{part}}} \Delta C_{\mathrm{B1}} \le \tau) \land (\min_{V_{\mathrm{part}}} \Delta C_{\mathrm{B1}} < -\tau)$ | $1$ | `declared_participants` | No (if local) |
| `R5_complete_affected_veto_B1` | $V_{\mathrm{aff}}$ | $(\max_{V_{\mathrm{aff}}} \Delta C_{\mathrm{B1}} \le \tau) \land (\min_{V_{\mathrm{aff}}} \Delta C_{\mathrm{B1}} < -\tau)$ | $2$ | None | **Yes** (2-hop) |
| `R6_score_changed_sum_B1` | $V_{\Delta C}$ | $\sum_{v \in V_{\Delta C}} \Delta C_{\mathrm{B1}}(v) < -\tau$ | $2$ | None | **Yes** (2-hop) |

---

## 2. Diagnostic Separation Witnesses (`SW1–SW5`)

All five pairwise non-equivalences are constructively proved in `lco_p3_core/experiments_abc.py` (`results/experiment_abc_summary.json`):

1. **`SW1_partner_gain_masks_partner_loss` (Aggregate Sum vs. Independent Participant Veto on a Single Transport Write):**
   - Edge $e_{uv}$ connects frustrated $u$ (two $-e_0$ leaves) to coherent $v$ (four $+e_0$ leaves). A small rotation $\ell_{uv}: 0 \to 0.05$ **improves** $u$'s dispersion-inclusive `B1` score while **worsening** $v$'s `B1` score, with $\Delta C_{\mathrm{B1}}(u) + \Delta C_{\mathrm{B1}}(v) < 0$.
   - `P1`, `P2`, `R1_natural_written_sum_B1`: **Accept** (concealing $v$'s deterioration).
   - `R2_natural_written_veto_B1`: **Reject** ($v$ vetoes the bilateral relation change).
2. **`SW2_written_improves_nonparticipants_worsen` (Natural Written Scope vs. Complete Affected Scope):**
   - `BW3` stage-1 (`s_1 -> +e_1`): written vertex `s_1` improves (`-0.140625`), while passive neighbors worsen (`+0.171875` net).
   - `P1, R1, R2, R2s`: **Accept**; `P2, R5, R6`: **Reject**.
3. **`SW3_pareto_nonincrease_vs_strict_unanimous` (Non-Worsening Veto `R2` vs. Strict Unanimous `R2s`):**
   - Two-mode update where $u$ resolves $2 \to 0$ ($\Delta C < 0$) and $v$ undergoes an exact neutral swap $[0, 2] \to [2, 0]$ ($\Delta C = 0$).
   - `R2_natural_written_veto_B1`: **Accept**; `R2s_natural_strict_unanimous_B1`: **Reject**.
4. **`SW4_complete_b1_improves_while_L_increases` (Complete Local Score Descent vs. Single-Counted Relational Descent):**
   - `BW0_K3` seed (`v_0: east -> north`): $B = 0.68, R = 1.00, \Delta L = +0.32 > 0$, yet dispersion drops sharply enough that **even `P2_complete_B1` strictly improves** (`-0.2553 < 0`).
   - `P1, P2, R1, R2`: **Accept**; `P3_total_relational` and `P5_initiating_mean`: **Reject**.
5. **`SW5_caller_omits_transport_endpoint` (Caller `V_init` Metadata vs. Write-Derived `V_nat`):**
   - On $P_3$, rotating $e_{01}$ ($0 \to 0.1$) with caller-supplied `initiating_vertices=(1,)` omits leaf $0$: `P1` and `R3` **Accept** (`-0.008889`), whereas write-derived `R1` and `R2` automatically include both endpoints $(0, 1)$ and **Reject** (`+0.068611`).
