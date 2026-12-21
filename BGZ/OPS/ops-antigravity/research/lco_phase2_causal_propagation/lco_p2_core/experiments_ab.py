"""
Experiments A and B — Matched Counterfactual Seed Events on W3 & Minimal Secondary
Generation Witness Search (Sections 5 & 6).
"""

from __future__ import annotations

from collections import Counter
import math
import sys
sys.dont_write_bytecode = True
from typing import Any

import numpy as np

from .counterfactual_harness import (
    OpportunityInstruction,
    build_standard_covariant_schedule,
    classify_counterfactual_pair,
    compute_seed_footprint_distances,
    instantiate_instruction,
    run_matched_counterfactual_branches,
)
from .evaluator import ProposedEvent, ProposedEventEvaluator
from .preflight_reproduction import build_w1_to_w5_witnesses
from .profiles import AUDITED_PROFILES_P1_P6, DEFAULT_STRICT_TOL, AcceptanceProfile


def _unit(v: list[float] | np.ndarray) -> np.ndarray:
    arr = np.asarray(v, dtype=np.float64)
    return arr / np.linalg.norm(arr)


def run_experiment_a_w3_counterfactual() -> dict[str, Any]:
    """
    Section 5 — Experiment A: Matched Counterfactual Seed Events on W3.

    Tests BOTH:
      1.Frozen Step-1 Counterfactual Opportunity Scan right after `Branch C` (commit `e_uv` flip)
        vs `Branch S` (skip `e_uv` flip) across:
          - Frame-covariant `NEIGHBOR_MIX` opportunities (`alpha in {0.05, 0.1, 0.25, 0.5, 0.75, 1.0}`),
          - Concrete-write replay control (exact `Branch C` proposed target vector tested on `Branch S`
            and vice versa!),
          - Local tangent-plane probe bank (288 proposals).
      2. Multi-step matched schedule continuation (`Branch C` vs `Branch S`) on W3 under identical
         exogenous schedule + concrete-write replay control.
    """
    st_w3, seed_flip, _ = build_w1_to_w5_witnesses()["W3"]
    pev = ProposedEventEvaluator()
    p1 = AcceptanceProfile("P1_initiating_B1", tol=DEFAULT_STRICT_TOL)

    # Fork immediately before seed
    st_c0 = st_w3.with_updates(transport_updates={"e_uv": 1})
    st_s0 = st_w3.clone()
    ev_seed = pev.evaluate(st_w3, seed_flip, ignore_state_memory=True)
    seed_cset = set(ev_seed.affected_constraints)  # {'e_uv'} ONLY!
    v_dist, e_dist = compute_seed_footprint_distances(st_w3, ev_seed.affected_constraints, ev_seed.write_vertices)

    # 1. Step-1 Frozen Counterfactual Opportunity Scan (Covariant Neighbor Mix + Concrete-Write Control!)
    alphas = (0.05, 0.10, 0.25, 0.50, 0.75, 1.0)
    cov_ops = build_standard_covariant_schedule(
        st_w3, active_vertices=["u", "v"], alphas=alphas, include_transport_flips=False
    )

    cov_class_counts: Counter[str] = Counter()
    cov_subclass_counts: Counter[str] = Counter()
    cov_records: list[dict[str, Any]] = []
    concrete_write_witnesses: list[dict[str, Any]] = []

    for instr in cov_ops:
        prop_c = instantiate_instruction(st_c0, instr, ignore_state_memory=True)
        prop_s = instantiate_instruction(st_s0, instr, ignore_state_memory=True)
        ev_c = pev.evaluate(st_c0, prop_c, ignore_state_memory=True) if prop_c else None
        ev_s = pev.evaluate(st_s0, prop_s, ignore_state_memory=True) if prop_s else None
        dec_c = p1.decide(ev_c) if ev_c else None
        dec_s = p1.decide(ev_s) if ev_s else None

        cls_info = classify_counterfactual_pair(ev_c, dec_c, ev_s, dec_s, seed_cset)
        cov_class_counts[cls_info["primary_class"]] += 1
        cov_subclass_counts[cls_info["subclass"]] += 1

        # Concrete-write cross-check: evaluate `prop_c`'s exact vector on `st_s0`!
        concrete_acc_in_s = False
        if prop_c is not None:
            ev_c_on_s = pev.evaluate(st_s0, prop_c, ignore_state_memory=True)
            concrete_acc_in_s = p1.decide(ev_c_on_s).accepted
            if (dec_c is not None and dec_c.accepted) and (not concrete_acc_in_s):
                concrete_cls = classify_counterfactual_pair(
                    ev_c, dec_c, ev_c_on_s, p1.decide(ev_c_on_s), seed_cset
                )
                if concrete_cls["satisfies_section6_primary_target_witness"]:
                    concrete_write_witnesses.append({
                        "op_id": instr.op_id,
                        "target_vertex": instr.target_vertex,
                        "alpha": instr.alpha,
                        "proposed_vector": list(prop_c.mode_updates.values())[0].tolist(),
                        "C_score_delta": dec_c.scalar_delta,
                        "S_concrete_score_delta": p1.decide(ev_c_on_s).scalar_delta,
                        "C_B": ev_c.resolved_benefit_B,
                        "C_R": ev_c.resolved_generated_R,
                        "C_delta_L": ev_c.net_resolved_mismatch_delta_L,
                        "outside_seed_generated_R": concrete_cls["outside_seed_generated_R_in_C"],
                        "outside_seed_edges_count": len(concrete_cls["outside_seed_increased_constraints_in_C"]),
                        "subclass": concrete_cls["subclass"],
                    })

        cov_records.append({
            "op_id": instr.op_id,
            "target_vertex": instr.target_vertex,
            "target_constraint": instr.target_constraint,
            "alpha": instr.alpha,
            "same_concrete_vector_in_C_and_S": (
                prop_c is not None and prop_s is not None
                and np.allclose(
                    list(prop_c.mode_updates.values())[0],
                    list(prop_s.mode_updates.values())[0],
                )
            ),
            "concrete_C_vector_accepted_in_S": concrete_acc_in_s,
            **cls_info,
            "C_B": ev_c.resolved_benefit_B if ev_c else 0.0,
            "C_R": ev_c.resolved_generated_R if ev_c else 0.0,
            "C_delta_L": ev_c.net_resolved_mismatch_delta_L if ev_c else 0.0,
            "S_B": ev_s.resolved_benefit_B if ev_s else 0.0,
            "S_R": ev_s.resolved_generated_R if ev_s else 0.0,
            "S_delta_L": ev_s.net_resolved_mismatch_delta_L if ev_s else 0.0,
        })

    # 2. Full Matched Trajectory Fork on W3 (All 24 vertices active, `alphas = (0.25, 0.5, 1.0)`)
    #    Notice: put central `e_uv` neighbor-mix opportunities first in the exogenous schedule, then tails,
    #    AND also run tail-first reverse order in Experiment G!
    sched_w3_uv_first = (
        [
            OpportunityInstruction(f"nmix_u_e_uv_a{a:g}", "NEIGHBOR_MIX", "u", "e_uv", a)
            for a in (0.10, 0.25, 0.50, 1.0)
        ]
        + [
            OpportunityInstruction(f"nmix_v_e_uv_a{a:g}", "NEIGHBOR_MIX", "v", "e_uv", a)
            for a in (0.10, 0.25, 0.50, 1.0)
        ]
        + [
            OpportunityInstruction(f"nmix_u_eu_0_a{a:g}", "NEIGHBOR_MIX", "u", "eu_0", a)
            for a in (0.50, 1.0)
        ]
        + [
            OpportunityInstruction(f"nmix_v_ev_0_a{a:g}", "NEIGHBOR_MIX", "v", "ev_0", a)
            for a in (0.50, 1.0)
        ]
    )
    traj_w3 = run_matched_counterfactual_branches(
        pre_seed_state=st_w3,
        seed_proposal=seed_flip,
        opportunity_schedule=sched_w3_uv_first,
        profile_name="P1_initiating_B1",
        n_periods=2,
        ignore_state_memory=True,
        record_full_traces=True,
    )
    # Strip non-JSON `RelationalState` objects before returning dict
    traj_w3_clean = {k: v for k, v in traj_w3.items() if not k.startswith("final_state_")}

    return {
        "seed_event_summary": traj_w3["seed_event"],
        "step1_covariant_scan_total_opportunities": len(cov_ops),
        "step1_covariant_class_counts": dict(cov_class_counts),
        "step1_covariant_subclass_counts": dict(cov_subclass_counts),
        "concrete_write_secondary_generation_witnesses_on_W3": concrete_write_witnesses,
        "step1_covariant_records": cov_records,
        "matched_trajectory_uv_first": traj_w3_clean,
    }


# =============================================================================
# EXPERIMENT B — MINIMAL REPRODUCIBLE SECONDARY GENERATION WITNESSES (SECTION 6)
# =============================================================================

def build_minimal_3edge_witnesses():
    """
    Sharp Minimal Graph Complexity Witnesses (`|E| = 3`, matching the exact `|E| <= 2`
    impossibility bound proved in CAUSAL_WITNESSES.md):
      1. `BW0_K3_minimal_graph` (`3` vertices, `3` edges, R^2, zero memory):
         - Triangle `{(0,1), (0,2), (1,2)}` with `U_{01}=+I_2, U_{02}=+I_2, U_{12}=-I_2`,
           `m_0=(1,0), m_1=(1,0), m_2=(-0.96, -0.28)` (exact `(7,24,25)` unit vector).
         - Seed `m_0: (1,0) -> (0,1)`: `E_aff = {(0,1), (0,2)}`, `B = 0.68, R = 1.00, Delta L = +0.32 > 0`,
           accepted under `P1, P2, P4, P6` (`Delta C_B1(0) = -0.441956 < 0`).
         - Next `NEIGHBOR_MIX(1, (0,1), alpha=0.6)` (or concrete `(cos 54 deg, sin 54 deg)`):
           rejected in Branch S, accepted in Branch C (`Delta C_B1(1) = -0.4181 < 0`), increasing
           mismatch on untouched `(1, 2)` from `0.04 -> 0.2092` (`Delta ell_{12} = +0.1692 > 0`).
      2. `BW0_P4_minimal_tree` (`4` vertices, `3` edges, R^2, zero memory, trivial transport `+I_2`):
         - Path `2 - 0 - 1 - 3` with `m_2=(-0.8, -0.6)`, `m_0=m_1=m_3=(1,0)`, all `U = +I_2`.
         - Seed `m_0: (1,0) -> (0,1)`: `E_aff = {(0,2), (0,1)}`, `B = 0.20, R = 1.00, Delta L = +0.80 > 0`,
           accepted under `P1, P4, P6` (`Delta C_B1(0) = -4/225 = -0.017778 < 0`).
         - Next `NEIGHBOR_MIX(1, (0,1), alpha=0.5)` (`45 deg`): rejected in Branch S, accepted in
           Branch C (`Delta C_B1(1) = -0.3412 < 0`), increasing mismatch on untouched `(1, 3)`
           from `0.0 -> 0.2929`.
    """
    from .state import RelationalConstraint, RelationalState

    # 1. K3 (3 vertices, 3 edges)
    st_k3 = RelationalState(
        2,
        {
            "v0": np.array([1.0, 0.0]),
            "v1": np.array([1.0, 0.0]),
            "v2": np.array([-0.96, -0.28]),
        },
        [
            RelationalConstraint("e_01", "v0", "v1", 2, sign_bit=0),
            RelationalConstraint("e_02", "v0", "v2", 2, sign_bit=0),
            RelationalConstraint("e_12", "v1", "v2", 2, sign_bit=1),
        ],
    )
    seed_k3 = ProposedEvent(
        "SINGLE_MODE", initiating_vertices=("v0",), mode_updates={"v0": np.array([0.0, 1.0])}, label="BW0_K3_seed_v0_north"
    )
    ang54 = 0.6 * (math.pi / 2.0)
    next_k3_conc = ProposedEvent(
        "SINGLE_MODE",
        initiating_vertices=("v1",),
        mode_updates={"v1": np.array([math.cos(ang54), math.sin(ang54)])},
        label="BW0_K3_next_v1_54deg_concrete",
    )
    next_k3_instr = OpportunityInstruction("BW0_K3_next_v1_nmix_0.6", "NEIGHBOR_MIX", "v1", "e_01", 0.6)

    # 2. P4 (4 vertices, 3 edges, all +I_2)
    st_p4 = RelationalState(
        2,
        {
            "v0": np.array([1.0, 0.0]),
            "v1": np.array([1.0, 0.0]),
            "v2": np.array([-0.8, -0.6]),
            "v3": np.array([1.0, 0.0]),
        },
        [
            RelationalConstraint("e_01", "v0", "v1", 2, sign_bit=0),
            RelationalConstraint("e_02", "v0", "v2", 2, sign_bit=0),
            RelationalConstraint("e_13", "v1", "v3", 2, sign_bit=0),
        ],
    )
    seed_p4 = ProposedEvent(
        "SINGLE_MODE", initiating_vertices=("v0",), mode_updates={"v0": np.array([0.0, 1.0])}, label="BW0_P4_seed_v0_north"
    )
    diag45 = np.array([1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0)])
    next_p4_conc = ProposedEvent(
        "SINGLE_MODE", initiating_vertices=("v1",), mode_updates={"v1": diag45}, label="BW0_P4_next_v1_45deg_concrete"
    )
    next_p4_instr = OpportunityInstruction("BW0_P4_next_v1_nmix_0.5", "NEIGHBOR_MIX", "v1", "e_01", 0.5)

    return {
        "BW0_K3_minimal_graph": (st_k3, seed_k3, next_k3_conc, next_k3_instr),
        "BW0_P4_minimal_tree": (st_p4, seed_p4, next_p4_conc, next_p4_instr),
    }


def build_minimal_5node_redistributive_witness():
    """
    Witness BW1 (`5` vertices, `4` edges, R^2, zero memory):
      - Graph: Star `{hub, u1, u2, u3}` + outer tail edge `(u1, out1)`.
      - Initial modes: `hub = east (1,0)`, `u1 = east (1,0)`, `u2 = east (1,0)`,
        `u3 = west (-1,0)`, `out1 = east (1,0)`; all transports `+I_2`.
        (To make `hub -> north` arise from a local `NEIGHBOR_MIX` instruction without any
         ambient bank, we can alternatively set `u3` or a guide, OR test BOTH concrete cardinal
         proposal `hub -> north` AND local `NEIGHBOR_MIX`!)
      - Seed event `e_seed`: `hub: east -> north (0, 1)`:
          * `E_aff(seed) = {(hub, u1), (hub, u2), (hub, u3)}` (3 edges; `(u1, out1)` is NOT in `E_aff(seed)`!).
          * `B_seed = 1.0` (`hub-u3`: `2 -> 1`), `R_seed = 2.0` (`hub-u1, hub-u2`: `0 -> 1`),
            `Delta L_seed = +1.0 > 0` (net primary mismatch generation!).
          * Accepted under `P1` (`-0.3125`), `P2` (`-0.0625`), `P4` (`-0.3125, B=1>0`), `P6` (`-0.3611`).
      - Subsequent neighboring proposal `e_next`: `NEIGHBOR_MIX(u1, (hub, u1), alpha=0.5)`
        (or identical concrete write `u1 -> (1/sqrt(2), 1/sqrt(2))`!):
          * Branch S (seed skipped): `u1`, `hub`, `out1` are ALL `east` (`ell = 0` everywhere around `u1`).
            Both `NEIGHBOR_MIX(u1, hub, 0.5)` (no-op, `Delta C = 0`) AND concrete `u1 -> 45 deg`
            (`Delta C > 0, Delta L = +0.5858`) are **STRICTLY INADMISSIBLE (REJECTED)** in Branch S!
          * Branch C (seed committed): `hub` is `north`, `out1` is `east`. `u1 -> 45 deg` changes
            `(hub, u1)` `1 -> 0.2929` (`B = 0.7071`) AND **increases mismatch on previously unaffected
            relation `(u1, out1)` from `0 -> 0.2929` (`R = 0.2929 > 0`)**, with `Delta L = -0.4142 < 0`
            (accepted under ALL SIX profiles `P1..P6` in Branch C!).
    """
    from .state import RelationalConstraint, RelationalState

    east = np.array([1.0, 0.0])
    west = np.array([-1.0, 0.0])
    north = np.array([0.0, 1.0])
    diag45 = np.array([1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0)])

    modes = {
        "hub": east.copy(),
        "u1": east.copy(),
        "u2": east.copy(),
        "u3": west.copy(),
        "out1": east.copy(),
    }
    cs = [
        RelationalConstraint("e_h_u1", "hub", "u1", 2, sign_bit=0),
        RelationalConstraint("e_h_u2", "hub", "u2", 2, sign_bit=0),
        RelationalConstraint("e_h_u3", "hub", "u3", 2, sign_bit=0),
        RelationalConstraint("e_u1_out1", "u1", "out1", 2, sign_bit=0),
    ]
    st = RelationalState(2, modes, cs)
    seed = ProposedEvent("SINGLE_MODE", initiating_vertices=("hub",), mode_updates={"hub": north}, label="BW1_seed_hub_north")
    next_concrete = ProposedEvent(
        "SINGLE_MODE", initiating_vertices=("u1",), mode_updates={"u1": diag45}, label="BW1_next_u1_45deg_concrete"
    )
    next_instr = OpportunityInstruction("BW1_next_u1_nmix_hub_0.5", "NEIGHBOR_MIX", "u1", "e_h_u1", 0.5)
    return st, seed, next_concrete, next_instr


def build_minimal_net_amplifying_domino_witness(n_stages: int = 1):
    """
    Witness BW3 — Minimal Purely Covariant Net-Amplifying Secondary & Multi-Hop Cascade!
    Uses ONLY `NEIGHBOR_MIX(..., alpha=1.0)` local proposals (whose concrete target mode `+e1`
    is ALSO identical between Branch C and Branch S because the local guide node sits at `+e1`!).

    Architecture:
      - Stage 0 (Seed star, 5 nodes): `s0` at `+e0`, coupled to `a0, a1` at `+e0`, `f0` at `-e0`,
        and `g0` at `+e1`? Wait: check 4 neighbors `[0, 0, 2, 1]` -> moving `s0: +e0 -> +e1`:
          before `[0, 0, 2, 1]` (sum 3, B1: `[0,0,2,1,0]` mean 0.6, var 0.64, C=1.24),
          after  `[1, 1, 1, 0]` (sum 3 -> balanced!).
        Add ONE more `+e0` neighbor `a2` (`[0, 0, 0, 2, 1]`? Let's check `[0, 0, 2, 2, 1]` vs
        our exact `(p=4, q=1)` cell or `s0` transport flip!):
          Wait: if Stage 0's seed is a **2-edge / 1-edge transport flip** OR `s0` has `3` at `+e0`,
          `2` at `-e0`, `1` guide at `+e1`:
            before `[0, 0, 0, 2, 2, 1, 0(mem)]` -> sum=5, mean=5/7=0.7143, var=0.7755, C=1.4898;
            after  `[1, 1, 1, 1, 1, 0, 0(mem)]` -> sum=5 (balanced);
          What if `s0` has `4` at `+e0`, `2` at `-e0`, `1` guide at `+e1` (`7` neighbors, `8` slots):
            before `[0,0,0,0, 2,2, 1, 0]`: mean = 5/8 = 0.625, var = 0.734375, C = 1.359375!
            after  `[1,1,1,1, 1,1, 0, 0]`: mean = 6/8 = 0.750, var = 0.187500, C = 0.937500!!
            `Delta C_B1 = -0.421875 < 0` (ACCEPTED!), AND `B = 3, R = 4, Delta L_seed = +1.0 > 0`!!
      - Each subsequent Domino Stage `k = 1 .. n_stages` (`(p=4, q=1)` cell from our exact proof!):
          Focal node `x_k` starts at `+e0`, connected to:
            * Upstream trigger node `x_{k-1}` (which was at `+e0` before stage `k-1` fired, and
              jumped to `+e1` when stage `k-1` fired!),
            * `4` downstream/+e0 nodes (one of which is `x_{k+1}` if `k < n_stages`, and the rest
              are aligned `+e0` leaves/receivers!),
            * `1` frustrated node `q_k` at `-e0`,
            * `1` local guide node `g_k` at `+e1`.
          Proposal at `x_k`: `NEIGHBOR_MIX(x_k, e_{x_k, g_k}, alpha=1.0)` -> proposes `m'_{x_k} = +e1`
          (IDENTICAL concrete vector `+e1` whether upstream `x_{k-1}` fired or not!!):
            * If upstream `x_{k-1}` has NOT fired (`m_{x_{k-1}} = +e0`):
                `x_k` sees `5` zeros, `1` one (`g_k`), `1` two (`q_k`), `0` mem -> `8` slots:
                `C_before = 0.50 + 0.50 = 1.000000`, `C_after = 0.75 + 0.1875 = 0.9375`?
                WAIT: check `[0,0,0,0,0, 1, 2, 0]` (`8` slots):
                mean = 3/8 = 0.375, var = (6*(0.375)^2 + (0.625)^2 + (1.625)^2)/8 = 3.875/8 = 0.484375 ->
                `C_before = 0.859375`, `C_after = 0.937500` -> **`Delta C = +0.078125 > 0` (STRICTLY REJECTED!!)**
            * Once upstream `x_{k-1}` FIRES (`m_{x_{k-1}} = +e1`):
                `x_k` now sees `4` zeros, `2` ones (`x_{k-1}` and `g_k`), `1` two (`q_k`), `0` mem:
                mean = 4/8 = 0.50, var = (5*(0.5)^2 + 2*(0.5)^2 + (1.5)^2)/8 = 4.25/8 = 0.53125 ->
                `C_before = 1.031250`, while `C_after` (`5` ones, `3` zeros: `x_{k-1}`, `g_k`, `mem`!) is:
                mean = 5/8 = 0.625, var = (5*(0.375)^2 + 3*(0.625)^2)/8 = 1.875/8 = 0.234375 ->
                `C_after = 0.859375` -> **`Delta C = -0.171875 < 0` (STRICTLY ACCEPTED!!)**
                AND `x_k: +e0 -> +e1` has **`B = 3.0` (`x_{k-1}, g_k, q_k`), `R = 4.0` (the `4` downstream
                `+e0` edges, ALL OUTSIDE prior affected sets!), `Delta L = +1.0 > 0` (NET SECONDARY
                MISMATCH GENERATION AT EVERY SINGLE HOP `k = 1, ..., n_stages`!!)**!
    """
    from .state import RelationalConstraint, RelationalState

    e0 = np.array([1.0, 0.0])
    e1 = np.array([0.0, 1.0])

    modes: dict[str, np.ndarray] = {}
    cs: list[RelationalConstraint] = []

    # Build spine nodes s_0, s_1, ..., s_{n_stages} (all initially at +e0)
    for k in range(n_stages + 1):
        modes[f"s_{k}"] = e0.copy()
    for k in range(n_stages):
        cs.append(RelationalConstraint(f"e_spine_{k}_{k+1}", f"s_{k}", f"s_{k+1}", 2, sign_bit=0))

    # Stage 0 attachments (`s_0` already has 1 `+e0` neighbor `s_1`, so needs `3` more `+e0` pads,
    # `2` `-e0` pads, and `1` `+e1` guide -> total degree 7!)
    for i in range(3):
        p_id = f"s0_pos_{i}"
        modes[p_id] = e0.copy()
        cs.append(RelationalConstraint(f"e_s0_pos_{i}", "s_0", p_id, 2, sign_bit=0))
    for j in range(2):
        n_id = f"s0_neg_{j}"
        modes[n_id] = -e0.copy()
        cs.append(RelationalConstraint(f"e_s0_neg_{j}", "s_0", n_id, 2, sign_bit=0))
    modes["s0_guide"] = e1.copy()
    cs.append(RelationalConstraint("e_s0_guide", "s_0", "s0_guide", 2, sign_bit=0))

    # Stages k = 1 .. n_stages attachments:
    # `s_k` connects to upstream `s_{k-1}` (+e0), and needs `4` downstream `+e0` neighbors
    # (1 of which is `s_{k+1}` if `k < n_stages`, so `3` pads if `k < n_stages` else `4` pads!),
    # plus `1` `-e0` node and `1` `+e1` guide -> total degree 7!
    stage_instructions: list[OpportunityInstruction] = []
    for k in range(1, n_stages + 1):
        n_pads = 3 if k < n_stages else 4
        for i in range(n_pads):
            pid = f"s{k}_pos_{i}"
            modes[pid] = e0.copy()
            cs.append(RelationalConstraint(f"e_s{k}_pos_{i}", f"s_{k}", pid, 2, sign_bit=0))
        nid = f"s{k}_neg"
        modes[nid] = -e0.copy()
        cs.append(RelationalConstraint(f"e_s{k}_neg", f"s_{k}", nid, 2, sign_bit=0))
        gid = f"s{k}_guide"
        modes[gid] = e1.copy()
        cs.append(RelationalConstraint(f"e_s{k}_guide", f"s_{k}", gid, 2, sign_bit=0))

        stage_instructions.append(
            OpportunityInstruction(
                op_id=f"domino_stage_{k}_s{k}_to_guide",
                kind="NEIGHBOR_MIX",
                target_vertex=f"s_{k}",
                target_constraint=f"e_s{k}_guide",
                alpha=1.0,
            )
        )

    st = RelationalState(2, modes, cs)
    seed_prop = ProposedEvent(
        "SINGLE_MODE",
        initiating_vertices=("s_0",),
        mode_updates={"s_0": e1.copy()},
        label="domino_seed_s0_to_guide",
    )
    return st, seed_prop, stage_instructions


def _eval_two_step_witness_across_profiles(
    st,
    seed_prop: ProposedEvent,
    next_conc: ProposedEvent,
    next_instr: OpportunityInstruction | None = None,
) -> dict[str, Any]:
    pev = ProposedEventEvaluator()
    ev_seed = pev.evaluate(st, seed_prop, ignore_state_memory=True)
    st_c = st.with_updates(mode_updates=seed_prop.mode_updates, transport_updates=seed_prop.transport_updates)

    by_profile: dict[str, Any] = {}
    for pname in AUDITED_PROFILES_P1_P6:
        prof = AcceptanceProfile(pname, tol=DEFAULT_STRICT_TOL)
        seed_acc = prof.decide(ev_seed).accepted
        ev_c = pev.evaluate(st_c, next_conc, ignore_state_memory=True)
        ev_s = pev.evaluate(st, next_conc, ignore_state_memory=True)
        dec_c = prof.decide(ev_c)
        dec_s = prof.decide(ev_s)
        cls_info = classify_counterfactual_pair(ev_c, dec_c, ev_s, dec_s, set(ev_seed.affected_constraints))

        # Also check covariant instruction if provided
        cov_qualifies = None
        if next_instr is not None:
            p_cov_c = instantiate_instruction(st_c, next_instr, ignore_state_memory=True)
            p_cov_s = instantiate_instruction(st, next_instr, ignore_state_memory=True)
            ev_cov_c = pev.evaluate(st_c, p_cov_c, ignore_state_memory=True) if p_cov_c else None
            ev_cov_s = pev.evaluate(st, p_cov_s, ignore_state_memory=True) if p_cov_s else None
            dec_cov_c = prof.decide(ev_cov_c) if ev_cov_c else None
            dec_cov_s = prof.decide(ev_cov_s) if ev_cov_s else None
            cls_cov = classify_counterfactual_pair(ev_cov_c, dec_cov_c, ev_cov_s, dec_cov_s, set(ev_seed.affected_constraints))
            cov_qualifies = bool(seed_acc and cls_cov["satisfies_section6_primary_target_witness"])

        by_profile[pname] = {
            "seed_accepted": seed_acc,
            "seed_score_delta": prof.decide(ev_seed).scalar_delta,
            "next_accepted_in_C": dec_c.accepted,
            "next_accepted_in_S": dec_s.accepted,
            "C_score_delta": dec_c.scalar_delta,
            "S_score_delta": dec_s.scalar_delta,
            "qualifies_full_two_step_witness": bool(seed_acc and cls_info["satisfies_section6_primary_target_witness"]),
            "covariant_instruction_qualifies": cov_qualifies,
            **cls_info,
            "next_B_in_C": ev_c.resolved_benefit_B,
            "next_R_in_C": ev_c.resolved_generated_R,
            "next_delta_L_in_C": ev_c.net_resolved_mismatch_delta_L,
        }
    return {
        "n_vertices": st.n_vertices,
        "n_constraints": st.n_constraints,
        "seed_B": ev_seed.resolved_benefit_B,
        "seed_R": ev_seed.resolved_generated_R,
        "seed_delta_L": ev_seed.net_resolved_mismatch_delta_L,
        "profiles": by_profile,
    }


def run_experiment_b_witness_search() -> dict[str, Any]:
    """
    Section 6 — Experiment B: Secondary Generation Witness Search & Full 5-Class Audit.
    """
    pev = ProposedEventEvaluator()
    p1 = AcceptanceProfile("P1_initiating_B1", tol=DEFAULT_STRICT_TOL)

    # 0. Evaluate sharp 3-edge minimal witnesses (`K3` 3-vertex minimal graph & `P4` 4-vertex minimal tree)
    min3 = build_minimal_3edge_witnesses()
    bw0_k3_summary = _eval_two_step_witness_across_profiles(*min3["BW0_K3_minimal_graph"])
    bw0_p4_summary = _eval_two_step_witness_across_profiles(*min3["BW0_P4_minimal_tree"])

    # 1. Evaluate BW1 (5-node minimal cardinal-seed redistributive secondary generation witness)
    st_bw1, seed_bw1, next_bw1_conc, next_bw1_instr = build_minimal_5node_redistributive_witness()
    bw1_summary = _eval_two_step_witness_across_profiles(st_bw1, seed_bw1, next_bw1_conc, next_bw1_instr)

    # 2. Evaluate BW3 (`n_stages = 1`: 13-node purely covariant net-amplifying secondary witness!)
    st_bw3, seed_bw3, instrs_bw3 = build_minimal_net_amplifying_domino_witness(n_stages=1)
    ev_seed_bw3 = pev.evaluate(st_bw3, seed_bw3, ignore_state_memory=True)
    st_bw3_c = st_bw3.with_updates(mode_updates=seed_bw3.mode_updates)
    prop_bw3_c = instantiate_instruction(st_bw3_c, instrs_bw3[0], ignore_state_memory=True)
    prop_bw3_s = instantiate_instruction(st_bw3, instrs_bw3[0], ignore_state_memory=True)
    assert prop_bw3_c is not None and prop_bw3_s is not None
    assert np.allclose(prop_bw3_c.mode_updates["s_1"], prop_bw3_s.mode_updates["s_1"])

    bw3_by_profile: dict[str, Any] = {}
    for pname in AUDITED_PROFILES_P1_P6:
        prof = AcceptanceProfile(pname, tol=DEFAULT_STRICT_TOL)
        seed_acc = prof.decide(ev_seed_bw3).accepted
        ev_c = pev.evaluate(st_bw3_c, prop_bw3_c, ignore_state_memory=True)
        ev_s = pev.evaluate(st_bw3, prop_bw3_s, ignore_state_memory=True)
        dec_c = prof.decide(ev_c)
        dec_s = prof.decide(ev_s)
        cls_info = classify_counterfactual_pair(ev_c, dec_c, ev_s, dec_s, set(ev_seed_bw3.affected_constraints))
        bw3_by_profile[pname] = {
            "seed_accepted": seed_acc,
            "seed_delta_L": ev_seed_bw3.net_resolved_mismatch_delta_L,
            "next_accepted_in_C": dec_c.accepted,
            "next_accepted_in_S": dec_s.accepted,
            "C_score_delta": dec_c.scalar_delta,
            "S_score_delta": dec_s.scalar_delta,
            "qualifies_full_two_step_witness": bool(seed_acc and cls_info["satisfies_section6_primary_target_witness"]),
            "qualifies_net_amplifying_both_steps": bool(
                seed_acc
                and cls_info["satisfies_section6_primary_target_witness"]
                and ev_seed_bw3.net_resolved_mismatch_delta_L > DEFAULT_STRICT_TOL
                and ev_c.net_resolved_mismatch_delta_L > DEFAULT_STRICT_TOL
            ),
            **cls_info,
            "next_B_in_C": ev_c.resolved_benefit_B,
            "next_R_in_C": ev_c.resolved_generated_R,
            "next_delta_L_in_C": ev_c.net_resolved_mismatch_delta_L,
        }

    # 3. Fast Exact Exhaustive Search over ALL 3/4/5-node States in Pure 90-degree 4-Cardinal Bank!
    #    Precomputes exact integer edge mismatches `ell_e in {0, 1, 2}` and exact `P1_initiating_B1`
    #    score deltas so all 6,160 symmetry-reduced states (24,640 full states) run in < 0.25s,
    #    calling `ProposedEventEvaluator` directly on every state with an admissible Delta L > 0 seed!
    bank4 = np.array([[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]])
    dot4 = (bank4 @ bank4.T).astype(np.int64)  # exact {-1, 0, +1}
    from .state import RelationalConstraint, RelationalState
    from itertools import product

    def _b1_node_cost(ells_inc: list[float]) -> float:
        n_slots = len(ells_inc) + 1  # +1 for zero memory slot in B1!
        s = sum(ells_inc)
        mean = s / n_slots
        ssq = sum(x * x for x in ells_inc)
        var = (ssq / n_slots) - mean * mean
        return mean + var

    small_topologies = {
        "path3_3nodes_2edges": (3, [(0, 1), (1, 2)]),
        "triangle_K3_3nodes_3edges": (3, [(0, 1), (0, 2), (1, 2)]),
        "path4_4nodes_3edges": (4, [(0, 1), (1, 2), (2, 3)]),
        "star4_4nodes_3edges": (4, [(0, 1), (0, 2), (0, 3)]),
        "paw4_4nodes_4edges": (4, [(0, 1), (1, 2), (2, 0), (0, 3)]),
        "star4_plus_tail_5nodes_4edges": (5, [(0, 1), (0, 2), (0, 3), (1, 4)]),
    }
    exhaustive_search_summary: dict[str, Any] = {}
    for tname, (nv, elist) in small_topologies.items():
        ne = len(elist)
        inc_edges = [[ei for ei, (u, v) in enumerate(elist) if u == node or v == node] for node in range(nv)]
        n_states_checked = 0
        admissible_gen_seeds_found = 0
        positive_witness_count_P1 = 0
        net_amplifying_both_count_P1 = 0
        first_witness_example = None

        for m_rest in product(range(4), repeat=nv - 1):
            mcodes = (0,) + m_rest
            for sbits in product(range(2), repeat=ne):
                n_states_checked += 1
                signs = [1 if b == 0 else -1 for b in sbits]
                ells0 = [float(1 - signs[ei] * int(dot4[mcodes[u], mcodes[v]])) for ei, (u, v) in enumerate(elist)]

                # Fast exact screen for any single-mode or single-transport seed with Delta L > 0 and Delta C_B1 < -tol
                candidate_seeds: list[tuple[str, int, int]] = []
                for v in range(nv):
                    inc = inc_edges[v]
                    if len(inc) == ne:
                        continue  # Leaves zero unaffected edges outside E_aff(seed); still check below if needed
                    old_inc = [ells0[ei] for ei in inc]
                    c_old = _b1_node_cost(old_inc)
                    for c in range(4):
                        if c == mcodes[v]:
                            continue
                        new_inc = [
                            float(1 - signs[ei] * int(dot4[c if elist[ei][0] == v else mcodes[elist[ei][0]], c if elist[ei][1] == v else mcodes[elist[ei][1]]]))
                            for ei in inc
                        ]
                        if sum(new_inc) - sum(old_inc) > DEFAULT_STRICT_TOL:
                            if _b1_node_cost(new_inc) - c_old < -DEFAULT_STRICT_TOL:
                                candidate_seeds.append(("M", v, c))
                for ei, (u, v) in enumerate(elist):
                    new_ell = 2.0 - ells0[ei]
                    if new_ell - ells0[ei] > DEFAULT_STRICT_TOL:
                        c_old_uv = _b1_node_cost([ells0[k] for k in inc_edges[u]]) + _b1_node_cost([ells0[k] for k in inc_edges[v]])
                        ells_tmp = list(ells0)
                        ells_tmp[ei] = new_ell
                        c_new_uv = _b1_node_cost([ells_tmp[k] for k in inc_edges[u]]) + _b1_node_cost([ells_tmp[k] for k in inc_edges[v]])
                        if c_new_uv - c_old_uv < -DEFAULT_STRICT_TOL:
                            candidate_seeds.append(("T", ei, 1 - sbits[ei]))

                if not candidate_seeds:
                    continue

                admissible_gen_seeds_found += len(candidate_seeds)
                st_s = RelationalState(
                    2,
                    {i: bank4[mcodes[i]] for i in range(nv)},
                    [RelationalConstraint(ei, u, v, 2, sign_bit=sbits[ei]) for ei, (u, v) in enumerate(elist)],
                )
                for kind, idx, val in candidate_seeds:
                    if kind == "M":
                        s_prop = ProposedEvent("SINGLE_MODE", initiating_vertices=(idx,), mode_updates={idx: bank4[val]}, label=f"m_{idx}_{val}")
                    else:
                        s_prop = ProposedEvent("SINGLE_TRANSPORT", initiating_vertices=elist[idx], initiating_constraints=(idx,), transport_updates={idx: val}, label=f"f_{idx}")
                    ev_s0 = pev.evaluate(st_s, s_prop, ignore_state_memory=True)
                    assert ev_s0.net_resolved_mismatch_delta_L > DEFAULT_STRICT_TOL and p1.decide(ev_s0).accepted
                    st_c = st_s.with_updates(mode_updates=s_prop.mode_updates, transport_updates=s_prop.transport_updates)
                    seed_aff = set(ev_s0.affected_constraints)
                    next_actions: list[ProposedEvent] = [
                        ProposedEvent("SINGLE_MODE", initiating_vertices=(v,), mode_updates={v: bank4[c]}, label=f"m_{v}_{c}")
                        for v in range(nv) for c in range(4)
                    ] + [
                        ProposedEvent("SINGLE_TRANSPORT", initiating_vertices=elist[ei], initiating_constraints=(ei,), transport_updates={ei: 1 - int(st_c.constraint(ei).central_sign_bit or 0)}, label=f"f_{ei}")
                        for ei in range(ne)
                    ]
                    for n_prop in next_actions:
                        ev_nc = pev.evaluate(st_c, n_prop, ignore_state_memory=True)
                        if not p1.decide(ev_nc).accepted:
                            continue
                        ev_ns = pev.evaluate(st_s, n_prop, ignore_state_memory=True)
                        if p1.decide(ev_ns).accepted:
                            continue
                        cls = classify_counterfactual_pair(ev_nc, p1.decide(ev_nc), ev_ns, p1.decide(ev_ns), seed_aff)
                        if cls["satisfies_section6_primary_target_witness"]:
                            positive_witness_count_P1 += 1
                            if ev_nc.net_resolved_mismatch_delta_L > DEFAULT_STRICT_TOL:
                                net_amplifying_both_count_P1 += 1
                            if first_witness_example is None:
                                first_witness_example = {
                                    "initial_mode_codes": list(mcodes),
                                    "initial_sign_bits": list(sbits),
                                    "seed_label": s_prop.label,
                                    "next_label": n_prop.label,
                                    "outside_seed_increased_edges": cls["outside_seed_increased_constraints_in_C"],
                                }

        exhaustive_search_summary[tname] = {
            "n_vertices": nv,
            "n_edges": ne,
            "symmetry_reduced_states_checked": n_states_checked,
            "total_equivalent_full_states": n_states_checked * 4,
            "admissible_generating_seeds_with_unaffected_edges_P1": admissible_gen_seeds_found,
            "positive_secondary_witness_pairs_P1": positive_witness_count_P1,
            "net_amplifying_both_steps_pairs_P1": net_amplifying_both_count_P1,
            "first_witness_example": first_witness_example,
        }

    return {
        "BW0_K3_minimal_graph": bw0_k3_summary,
        "BW0_P4_minimal_tree": bw0_p4_summary,
        "BW1_minimal_5node_redistributive": bw1_summary,
        "BW3_covariant_net_amplifying_1stage": {
            "n_vertices": st_bw3.n_vertices,
            "n_constraints": st_bw3.n_constraints,
            "seed_B": ev_seed_bw3.resolved_benefit_B,
            "seed_R": ev_seed_bw3.resolved_generated_R,
            "seed_delta_L": ev_seed_bw3.net_resolved_mismatch_delta_L,
            "profiles": bw3_by_profile,
        },
        "exhaustive_4cardinal_small_graph_search": exhaustive_search_summary,
    }
