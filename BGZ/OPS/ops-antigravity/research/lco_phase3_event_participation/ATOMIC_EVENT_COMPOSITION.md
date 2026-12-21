# Atomicity and Relational Event Composition — Experiment C

## 1. Software Transaction Atomicity vs. Relational Event Semantics

`lco_p3_core` separates two concepts that must not be conflated:
1. **Software Transaction Atomicity (`commit_proposal_atomic`):** An implementation guarantee that a validated update dictionary is applied all-at-once without partial mutation on error. Any arbitrary set of disjoint writes can be wrapped in a software transaction.
2. **Relational Event Atomicity (`event_axiom.md`, `event_filtration_D1.md`):** A structural calculus requirement that an event be a **connected, bounded-locality transition that is irreducible (minimal) relative to the active admissibility and decomposition grammar**.

---

## 2. Five Canonical Composition Witnesses (`CW1a–CW4`)

Evaluated in `lco_p3_core/experiments_abc.py` (`results/experiment_abc_summary.json`):

| Witness | Connected Support? | $A$ Alone | $B$ Alone | $A \to B$ | $B \to A$ | Joint (`R1` Sum) | Joint (`R2` Veto) | D1-Minimal (`R2`)? |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `CW1a_two_mode_synergistic_barrier` | Yes | Reject | Reject | Fail | Fail | **Accept** | **Accept** | **Yes** |
| `CW1b_mode_and_transport_synergy` | Yes | Reject | Reject | Fail | Fail | **Accept** | **Accept** | **Yes** |
| `CW2_order_dependent_and_veto_divergent` | Yes | **Accept** | Reject | **Succeeds** | Fail | **Accept** | **Reject** | No |
| `CW3_admissible_constituents_inadmissible_joint` | Yes | **Accept** | **Accept** | Stops after $A$ | Stops after $B$ | **Reject** | **Reject** | No |
| `CW4_disjoint_subsidy_bundle` | **No** | **Accept** | Reject | Fail | Fail | **Accept** (subsidy!) | **Reject** | No |

### Mechanistic Findings
1. **Genuine Irreducible Joint Events Exist (`CW1a`, `CW1b`):**
   - On tilted $P_4$ ($a \text{—} u \text{—} v \text{—} b$ with $a, b$ at $\pm 170^\circ$ and $u, v$ at $0^\circ$), flipping either $u$ or $v$ alone creates a $180^\circ$ internal clash on $e_{uv}$ ($\Delta L_1 = +2(1 - \cos 10^\circ) = +0.0304 > 0$, rejected under **all** policies). Flipping $(u, v)$ jointly keeps $\ell_{uv} = 0$ and resolves both outer links ($\Delta L_{12} = -4\cos 10^\circ = -3.9392 < 0$), accepted under all 14 policies including `R2` and `R5`.
   - Similarly, `CW1b` proves that a joint `(mode + incident transport)` update can cross a barrier where neither the mode flip nor the transport flip is independently admissible.
2. **Sequential Causal Chains Need Not Be Admissible Joint Events (`CW2`):**
   - In `BW1` ($A$: `hub -> north`, $B$: `u_1 -> 45 deg`), sequence $A \to B$ is admissible under **both** `R1` and `R2` because $u_1$ improves *relative to the post-$A$ state* ($0.5556 \to 0.2143$). However, evaluated as a single atomic jump $(A + B)$ from the initial state, $u_1$ **worsens** relative to its initial zero-mismatch neighborhood ($0.0 \to 0.2143$), so **`R2_natural_written_veto_B1` rejects the joint event $(A+B)$**—and `event_filtration_D1.md` §4 independently rejects $(A+B)$ as non-minimal because $A \to B$ is already an admissible decomposition!
3. **Admissible Constituents Can Mutually Interfere (`CW3`):**
   - On $u(+e_0) \text{—} v(-e_0)$, $u \to -e_0$ alone ($\Delta L = -2$) and $v \to +e_0$ alone ($\Delta L = -2$) are both admissible, whereas simultaneous $(u \to -e_0, v \to +e_0)$ swaps them with $\Delta L = 0$ (inadmissible).
4. **Cross-Subsidy Hazard Under Sum Aggregation (`CW4`):**
   - Bundling an admissible resolution $A$ ($\Delta L = -2$) with a disconnected harmful write $B$ ($\Delta L = +0.5$) is **falsely accepted** by sum policies (`P1, P2, R1, R3`), whereas **both** participant veto (`R2`) and D1 connected-support / minimality rules reject it.

---

## 3. Upstream Event-Composition Constraints Required

To prevent arbitrary write-bundling from manufacturing artificial admissibility, an upstream multi-write event grammar must specify:
1. **Natural Participation Completeness:** $V_{\mathrm{nat}} = V_{\mathrm{write}} \cup V_{\mathrm{mem\_write}} \cup \operatorname{endpoints}(E_{\mathrm{write}}) \subseteq V_{\mathrm{part}}$.
2. **Connected Affected Support:** The graph of affected relations $E_{\mathrm{aff}}$ must form a single connected component within a declared bounded diameter.
3. **No-Cross-Subsidy / D1 Minimality:** Either enforce independent participant non-worsening (`R2`/`R4`) or enforce D1 minimality (rejecting composite writes that decompose into admissible sub-events).
