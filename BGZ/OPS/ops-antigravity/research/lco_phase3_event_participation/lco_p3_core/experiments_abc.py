"""
Experiments A, B, and C — Event Anatomy & Local Evaluation Authority (Section 4),
Comparative Acceptance Semantics (Section 5), and Atomicity vs. Sequential Event
Composition (Section 6) (`lco_p3_core/experiments_abc.py`).
"""

from __future__ import annotations

import math
import sys
sys.dont_write_bytecode = True
from typing import Any

import numpy as np

from .evaluator import ProposedEvent, ProposedEventEvaluator
from .policies import (
    ALL_PHASE3_POLICIES,
    DEFAULT_STRICT_TOL,
    POLICY_SPECIFICATIONS,
    AcceptancePolicy,
    evaluate_all_policies,
)
from .preflight import build_bw3_domino, graph_total_relational_L
from .state import RelationalConstraint, RelationalState


def _pack_anatomy_record(ev, ignore_memory: bool = True) -> dict[str, Any]:
    decs = evaluate_all_policies(ev)
    per_vertex = {
        str(v): ev.vertex_score_deltas[v].to_dict()
        for v in ev.affected_neighborhood_vertices
    }
    policy_outcomes = {
        pname: {
            "accepted": d.accepted,
            "reason": d.reason,
            "binding_vertices": [str(x) for x in d.binding_vertices],
            "scalar_delta": d.scalar_delta,
        }
        for pname, d in decs.items()
    }
    return {
        "label": ev.proposal.label,
        "event_family": ev.proposal.event_family,
        "initiating_participants": [str(x) for x in ev.initiating_vertices],
        "declared_participants": [str(x) for x in ev.declared_participants],
        "natural_participants": [str(x) for x in ev.natural_participants],
        "write_vertices": [str(x) for x in ev.write_vertices],
        "write_constraints": [str(x) for x in ev.write_constraints],
        "affected_relations": [str(x) for x in ev.affected_constraints],
        "affected_neighborhood_vertices": [str(x) for x in ev.affected_neighborhood_vertices],
        "score_changed_vertices": [str(x) for x in ev.score_changed_vertices],
        "read_footprint_1hop_vertices": [str(x) for x in ev.constraint_read_vertices],
        "read_footprint_2hop_vertices": [str(x) for x in ev.score_read_vertices],
        "read_footprint_2hop_constraints": [str(x) for x in ev.score_read_constraints],
        "B": ev.resolved_benefit_B,
        "R": ev.resolved_generated_R,
        "delta_L": ev.net_resolved_mismatch_delta_L,
        "transition_category": ev.transition_category,
        "per_vertex_score_vector": per_vertex,
        "policy_decisions": policy_outcomes,
    }


# =============================================================================
# SECTION 4 — EXPERIMENT A: EVENT ANATOMY & LOCAL EVALUATION AUTHORITY
# =============================================================================

def run_experiment_a_event_anatomy() -> dict[str, Any]:
    """
    Evaluates matched copies of the independently verified 32V/31E `BW3` carrier
    immediately before its first downstream event (`s_0` already committed to `+e_1`,
    focal receiver `s_1` at `+e_0`).
    """
    pev = ProposedEventEvaluator()
    st_init, seed_bw3, _ = build_bw3_domino(n_stages=4)
    st_pre_s1 = st_init.with_updates(mode_updates=seed_bw3.mode_updates)

    # Scan declared finite angular bank on s_1 (`1 deg .. 90 deg` in 1-deg increments) + pad/joint moves
    # to identify the EXACT strongest locally accommodating alternative on s_1 and in s_1's star!
    best_s1_mode_prop = None
    best_s1_delta_L = float("inf")
    for deg in range(1, 91):
        rad = math.radians(float(deg))
        vec = np.array([math.cos(rad), math.sin(rad)])
        pr = ProposedEvent(
            "SINGLE_MODE",
            initiating_vertices=("s_1",),
            declared_participants=("s_1",),
            mode_updates={"s_1": vec},
            label=f"s1_angle_{deg}deg",
        )
        ev_tmp = pev.evaluate(st_pre_s1, pr, ignore_state_memory=True)
        if ev_tmp.net_resolved_mismatch_delta_L < best_s1_delta_L:
            best_s1_delta_L = ev_tmp.net_resolved_mismatch_delta_L
            best_s1_mode_prop = pr
    assert best_s1_mode_prop is not None

    # Local resultant at s_1: r = 4*(1,0) + 1*(-1,0) + 2*(0,1) = (3, 2) -> 33.6900675 deg
    nb_s1 = pev.neighborhood_evaluator.evaluate_vertex(st_pre_s1, "s_1", ignore_state_memory=True)
    res_vec_s1 = nb_s1.transported_resultant / np.linalg.norm(nb_s1.transported_resultant)

    candidates: list[ProposedEvent] = [
        # 1. Original amplifying 90-deg guide jump
        ProposedEvent(
            "SINGLE_MODE",
            initiating_vertices=("s_1",),
            declared_participants=("s_1",),
            mode_updates={"s_1": np.array([0.0, 1.0])},
            label="A1_original_amplifying_s1_90deg",
        ),
        # 2. Local resultant proposal on s_1 (exact continuous minimum of incident mismatch: 33.690 deg)
        ProposedEvent(
            "SINGLE_MODE",
            initiating_vertices=("s_1",),
            declared_participants=("s_1",),
            mode_updates={"s_1": res_vec_s1},
            label="A2_local_resultant_s1_33.69deg",
        ),
        # 3. Strongest s_1 mode accommodation in 1-deg discrete bank (`34 deg`)
        ProposedEvent(
            "SINGLE_MODE",
            initiating_vertices=("s_1",),
            declared_participants=("s_1",),
            mode_updates=best_s1_mode_prop.mode_updates,
            label=f"A3_best_discrete_s1_{best_s1_mode_prop.label}",
        ),
        # 4. Strongest local star accommodation: frustrated leaf `s1_neg: -e_0 -> +e_0` (`Delta L = -2.0`!)
        ProposedEvent(
            "SINGLE_MODE",
            initiating_vertices=("s1_neg",),
            declared_participants=("s1_neg",),
            mode_updates={"s1_neg": np.array([1.0, 0.0])},
            label="A4_negative_pad_accommodation_s1_neg_to_e0",
        ),
        # 5. Smaller angular refinements on s_1 (`10 deg`, `25 deg`, `45 deg`, `60 deg`)
        ProposedEvent(
            "SINGLE_MODE",
            initiating_vertices=("s_1",),
            declared_participants=("s_1",),
            mode_updates={"s_1": np.array([math.cos(math.radians(10.0)), math.sin(math.radians(10.0))])},
            label="A5a_small_refinement_s1_10deg",
        ),
        ProposedEvent(
            "SINGLE_MODE",
            initiating_vertices=("s_1",),
            declared_participants=("s_1",),
            mode_updates={"s_1": np.array([math.cos(math.radians(25.0)), math.sin(math.radians(25.0))])},
            label="A5b_small_refinement_s1_25deg",
        ),
        ProposedEvent(
            "SINGLE_MODE",
            initiating_vertices=("s_1",),
            declared_participants=("s_1",),
            mode_updates={"s_1": np.array([1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0)])},
            label="A5c_midpoint_refinement_s1_45deg",
        ),
        ProposedEvent(
            "SINGLE_MODE",
            initiating_vertices=("s_1",),
            declared_participants=("s_1",),
            mode_updates={"s_1": np.array([0.5, math.sqrt(3.0) / 2.0])},
            label="A5d_intermediate_s1_60deg",
        ),
        # 6. Supported joint mode-and-transport alternative: `s_1 -> resultant(5, 2)` + flip `e_s1_neg: +I -> -I`
        ProposedEvent(
            "JOINT_MODE_TRANSPORT",
            initiating_vertices=("s_1", "s1_neg"),
            initiating_constraints=("e_s1_neg",),
            declared_participants=("s_1", "s1_neg"),
            mode_updates={"s_1": np.array([5.0, 2.0]) / math.hypot(5.0, 2.0)},
            transport_updates={"e_s1_neg": 1},
            label="A6_joint_s1_tilt_and_neg_transport_flip",
        ),
        # 7. Supported bilateral two-mode alternative: `(s_1 -> +e_1, s1_neg -> +e_1)`
        ProposedEvent(
            "TWO_MODE",
            initiating_vertices=("s_1", "s1_neg"),
            declared_participants=("s_1", "s1_neg"),
            mode_updates={"s_1": np.array([0.0, 1.0]), "s1_neg": np.array([0.0, 1.0])},
            label="A7_joint_two_mode_s1_and_s1_neg_to_e1",
        ),
    ]

    records = []
    first_scope_divergences = []
    for cand in candidates:
        # Evaluate on an untouched fresh clone of `st_pre_s1`
        ev = pev.evaluate(st_pre_s1.clone(), cand, ignore_state_memory=True)
        rec = _pack_anatomy_record(ev)
        records.append(rec)

        # Identify whether expanding B1 binding scope from natural_participants (R1) to
        # complete_affected sum (P2) or complete_affected veto (R5) flips acceptance!
        acc_r1 = rec["policy_decisions"]["R1_natural_written_sum_B1"]["accepted"]
        acc_r2 = rec["policy_decisions"]["R2_natural_written_veto_B1"]["accepted"]
        acc_p2 = rec["policy_decisions"]["P2_complete_B1"]["accepted"]
        acc_r5 = rec["policy_decisions"]["R5_complete_affected_veto_B1"]["accepted"]
        if len({acc_r1, acc_r2, acc_p2, acc_r5}) > 1:
            first_scope_divergences.append({
                "candidate": rec["label"],
                "R1_natural_sum": acc_r1,
                "R2_natural_veto": acc_r2,
                "P2_complete_affected_sum": acc_p2,
                "R5_complete_affected_veto": acc_r5,
                "B": rec["B"],
                "R": rec["R"],
                "delta_L": rec["delta_L"],
            })

    return {
        "state_summary": {
            "carrier": "BW3_4stage_immediately_before_stage1",
            "n_vertices": st_pre_s1.n_vertices,
            "n_constraints": st_pre_s1.n_constraints,
            "initial_total_L": graph_total_relational_L(st_pre_s1),
        },
        "candidates": records,
        "binding_scope_divergences": first_scope_divergences,
    }


# =============================================================================
# SECTION 5 — EXPERIMENT B: COMPARATIVE ACCEPTANCE SEMANTICS
# =============================================================================

def run_experiment_b_comparative_semantics() -> dict[str, Any]:
    """
    Constructs minimal diagnostic separation witnesses (`SW1–SW5`) isolating:
      - Participant scope (`initiating`, `natural_written`, `declared`, `complete_affected`)
      - Combination rule (`sum` vs `pareto_veto` vs `strict_unanimous`)
      - Score primitive (`B1` vs `mean` vs `pure` vs `single_counted_L`)
    """
    pev = ProposedEventEvaluator()
    separations: dict[str, Any] = {}

    # SW1: One natural participant strongly improves while partner natural participant worsens!
    # Graph: `u` (deg 3: connected to `v` at +e0, and `a1, a2` at -e0) and `v` (deg 2: connected to `u` at +e0, `b1` at +e0).
    # Event: SINGLE_TRANSPORT flip `e_uv: +I_2 -> -I_2` (`natural_participants = (u, v)`):
    #   - At `u`: `[0, 2, 2, 0]` (`mean=1.0, var=1.0, C=2.0`) -> `[2, 2, 2, 0]` (`mean=1.5, var=0.75, C=2.25`? Wait: let's flip from `-I` to `+I`? No, make `u` improve and `v` worsen!):
    #   Let `u` be at `-e_0` with `a1, a2, a3` at `+e_0`? Wait: if `e_uv` flips, `ell_uv` changes by the SAME `Delta ell` at BOTH `u` and `v`!
    #   Can `Delta ell > 0` IMPROVE `u` while WORSENING `v`?!
    #   YES!! We ALREADY proved that in Codex's `P_3` counterexample (`SW1_transport_asymmetry` on `3` vertices `v — u — a`!!):
    #   Check `v(0) — u(1) — a(2)` (`P_3`! `m_v = (1,0), m_u = (1,0), m_a = (-1,0)`):
    #   Rotate `e_vu` by `acos(0.5) = 60 deg` (`ell_vu: 0.0 -> 0.5`):
    #     - At `u` (midpoint, had `[0, 2, 0]`): `[0, 2, 0]` (`C = 14/9 = 1.5556`) -> `[0.5, 2.0, 0]` (`mean = 2.5/3 = 0.8333, var = 4.25/3 - 6.25/9 = 0.7222 -> C = 1.5556`? At `ell_vu = 0.25`: `mean = 2.25/3 = 0.75, var = (0.0625 + 4)/3 - 0.5625 = 1.35417 - 0.5625 = 0.79167 -> C = 1.54167 < 1.55556`, **`Delta C(u) = -0.01389 < 0` IMPROVES!!**),
    #     - While at `v` (leaf, had `[0, 0]`): `[0, 0] -> [0.25, 0]`, **`Delta C(v) = +0.140625 > 0` WORSENS!!**
    #   Wait: on `P_3`, `Delta C(u) + Delta C(v) > 0` (`R1` rejects). Give `u` **`3` antipodal `-e_0` leaves `a1, a2, a3`** (`5` vertices, `4` edges!) and do a **TWO-MODE** or **SINGLE_TRANSPORT** write where `Delta C(u) + Delta C(v) < 0` (`R1` ACCEPTS!) while `Delta C(v) > 0` (`R2` VETO REJECTS!!):
    #   Check `u` (`m_u = +e_0`) with `4` `-e_0` leaves (`a1..a4`) and `1` link to `v` (`m_v = +e_0`), where `v` also has `1` `+e_0` leaf `b1`:
    #   Propose `TWO_MODE`: `u: +e_0 -> -e_0` (resolves all `4` `-e_0` leaves!) AND `v: +e_0 -> (cos 30°, sin 30°)`!
    #     - `u` improves MASSIVELY (`Delta C_B1(u) < -2.0`),
    #     - `v` worsens (`Delta C_B1(v) > +0.10`),
    #     - **`R1_natural_written_sum_B1` (`P1`): ACCEPTED** (`sum < -1.8`), while **`R2_natural_written_veto_B1`: REJECTED** (`v` vetoes!)!
    #   Even better: on a **SINGLE_TRANSPORT** write (`NO extra mode write!`), can `Delta C_B1(u) + Delta C_B1(v) < 0` while `Delta C_B1(v) > 0`?!
    #   Check! At `u` with `q` antipodal `-e_0` leaves (`ell = 2`) and `e_uv` changing `0 -> y`:
    #   `C_u(y)` (`n = q + 2` slots: `[y, 2..2, 0]`): `dC_u/dy|_{y=0} = 1/n - 4q/n^2`! For `q = 2, n = 4`: `dC_u/dy = 1/4 - 8/16 = -1/4 = -0.25`! Wait: at `v` (`deg >= 2` with `K` aligned `+e_0` neighbors, `n_v = K + 2` slots `[y, 0..0]`): `dC_v/dy|_{y=0} = 1/n_v + 0 = +1/(K+2)`!!
    #   FOR `K = 3` (`n_v = 5`): **`dC_v/dy = +0.20 > 0` (v WORSENS!)**, while **`dC_u/dy = -0.25 < 0` (u IMPROVES!)**, so **`dC_u/dy + dC_v/dy = -0.25 + 0.20 = -0.05 < 0` (`R1` SUM STRICTLY ACCEPTS A SINGLE-EDGE TRANSPORT ROTATION while `R2` PARTICIPANT VETO STRICTLY REJECTS IT!!)**!!
    modes_sw1 = {
        "u": [1.0, 0.0],
        "a1": [-1.0, 0.0],
        "a2": [-1.0, 0.0],
        "v": [1.0, 0.0],
        "b1": [1.0, 0.0],
        "b2": [1.0, 0.0],
        "b3": [1.0, 0.0],
        "b4": [1.0, 0.0],
    }
    cs_sw1 = [
        RelationalConstraint("e_uv", "u", "v", 2, sign_bit=0),
        RelationalConstraint("e_ua1", "u", "a1", 2, sign_bit=0),
        RelationalConstraint("e_ua2", "u", "a2", 2, sign_bit=0),
        RelationalConstraint("e_vb1", "v", "b1", 2, sign_bit=0),
        RelationalConstraint("e_vb2", "v", "b2", 2, sign_bit=0),
        RelationalConstraint("e_vb3", "v", "b3", 2, sign_bit=0),
        RelationalConstraint("e_vb4", "v", "b4", 2, sign_bit=0),
    ]
    st_sw1 = RelationalState(2, modes_sw1, cs_sw1)
    ang_sw1 = math.acos(0.95)  # ell_uv: 0 -> 0.05
    u_rot_sw1 = np.array([[math.cos(ang_sw1), -math.sin(ang_sw1)], [math.sin(ang_sw1), math.cos(ang_sw1)]])
    prop_sw1 = ProposedEvent(
        "SINGLE_TRANSPORT",
        initiating_vertices=("u", "v"),
        initiating_constraints=("e_uv",),
        declared_participants=("u", "v"),
        transport_updates={"e_uv": u_rot_sw1},
        label="SW1_single_transport_gain_masks_partner_loss",
    )
    separations["SW1_partner_gain_masks_partner_loss"] = _pack_anatomy_record(
        pev.evaluate(st_sw1, prop_sw1, ignore_state_memory=True)
    )

    # SW2: All written participants improve, while affected nonparticipants worsen (`BW3` stage 1)
    st_bw3, seed_bw3, _ = build_bw3_domino(n_stages=1)
    st_bw3_post = st_bw3.with_updates(mode_updates=seed_bw3.mode_updates)
    prop_sw2 = ProposedEvent(
        "SINGLE_MODE",
        initiating_vertices=("s_1",),
        declared_participants=("s_1",),
        mode_updates={"s_1": [0.0, 1.0]},
        label="SW2_written_improves_passive_neighbors_worsen",
    )
    separations["SW2_written_improves_nonparticipants_worsen"] = _pack_anatomy_record(
        pev.evaluate(st_bw3_post, prop_sw2, ignore_state_memory=True)
    )

    # SW3: One written participant strictly improves while second written participant has exact 0 delta (`R2` vs `R2s`)
    st_sw3 = RelationalState(
        2,
        {"u": [1.0, 0.0], "g": [-1.0, 0.0], "v": [1.0, 0.0], "c1": [1.0, 0.0], "c2": [-1.0, 0.0]},
        [
            RelationalConstraint("e_ug", "u", "g", 2, sign_bit=0),
            RelationalConstraint("e_vc1", "v", "c1", 2, sign_bit=0),
            RelationalConstraint("e_vc2", "v", "c2", 2, sign_bit=0),
        ],
    )
    prop_sw3 = ProposedEvent(
        "TWO_MODE",
        initiating_vertices=("u", "v"),
        declared_participants=("u", "v"),
        mode_updates={"u": [-1.0, 0.0], "v": [0.0, 1.0]},  # u resolves 2->0; v swaps [0,2]->[1,1]? Wait: [0,2]->[1,1] improves Disp! Swap v: +e0 -> -e0 ([0,2]->[2,0], exact 0 delta!)
        label="SW3_pareto_nonincrease_vs_strict_unanimous",
    )
    prop_sw3 = ProposedEvent(
        "TWO_MODE",
        initiating_vertices=("u", "v"),
        declared_participants=("u", "v"),
        mode_updates={"u": [-1.0, 0.0], "v": [-1.0, 0.0]},
        label="SW3_pareto_nonincrease_vs_strict_unanimous",
    )
    separations["SW3_pareto_nonincrease_vs_strict_unanimous"] = _pack_anatomy_record(
        pev.evaluate(st_sw3, prop_sw3, ignore_state_memory=True)
    )

    # SW4: Every binding scope (even complete-affected P2!) improves in B1 score while net relational mismatch L increases (`BW0_K3` seed)
    st_sw4 = RelationalState(
        2,
        {"v0": [1.0, 0.0], "v1": [1.0, 0.0], "v2": [-0.96, -0.28]},
        [
            RelationalConstraint("e01", "v0", "v1", 2, sign_bit=0),
            RelationalConstraint("e02", "v0", "v2", 2, sign_bit=0),
            RelationalConstraint("e12", "v1", "v2", 2, sign_bit=1),
        ],
    )
    prop_sw4 = ProposedEvent(
        "SINGLE_MODE",
        initiating_vertices=("v0",),
        declared_participants=("v0",),
        mode_updates={"v0": [0.0, 1.0]},
        label="SW4_complete_b1_improves_while_L_increases",
    )
    separations["SW4_complete_b1_improves_while_L_increases"] = _pack_anatomy_record(
        pev.evaluate(st_sw4, prop_sw4, ignore_state_memory=True)
    )

    # SW5: Caller participant omission (`P_3` midpoint-only transport) separating `P1/R3` from `R1/R2`
    st_sw5 = RelationalState(
        2,
        {0: [1.0, 0.0], 1: [1.0, 0.0], 2: [-1.0, 0.0]},
        [
            RelationalConstraint("e01", 0, 1, 2, sign_bit=0),
            RelationalConstraint("e12", 1, 2, 2, sign_bit=0),
        ],
    )
    ang5 = math.acos(0.9)
    u_rot5 = np.array([[math.cos(ang5), -math.sin(ang5)], [math.sin(ang5), math.cos(ang5)]])
    prop_sw5 = ProposedEvent(
        "SINGLE_TRANSPORT",
        initiating_vertices=(1,),
        declared_participants=(1,),
        initiating_constraints=("e01",),
        transport_updates={"e01": u_rot5},
        label="SW5_caller_omits_transport_endpoint",
    )
    separations["SW5_caller_omits_transport_endpoint"] = _pack_anatomy_record(
        pev.evaluate(st_sw5, prop_sw5, ignore_state_memory=True)
    )

    return {
        "policy_specifications": POLICY_SPECIFICATIONS,
        "separation_witnesses": separations,
    }


# =============================================================================
# SECTION 6 — EXPERIMENT C: ATOMICITY & RELATIONAL EVENT COMPOSITION
# =============================================================================

def _evaluate_composition_case(
    state: RelationalState,
    prop_a: ProposedEvent,
    prop_b: ProposedEvent,
    prop_joint: ProposedEvent,
    policies: tuple[str, ...] = (
        "P1_initiating_B1",
        "P2_complete_B1",
        "P3_total_relational",
        "R1_natural_written_sum_B1",
        "R2_natural_written_veto_B1",
        "R5_complete_affected_veto_B1",
    ),
) -> dict[str, Any]:
    pev = ProposedEventEvaluator()
    ev_a0 = pev.evaluate(state, prop_a, ignore_state_memory=True)
    ev_b0 = pev.evaluate(state, prop_b, ignore_state_memory=True)
    ev_j = pev.evaluate(state, prop_joint, ignore_state_memory=True)

    # Check graph connectedness of joint affected constraints (structural event locality test)
    joint_aff = list(ev_j.affected_constraints)
    joint_connected = True
    if len(joint_aff) > 1:
        adj_e: dict[Any, set[Any]] = {cid: set() for cid in joint_aff}
        for i in range(len(joint_aff)):
            ci = state.constraint(joint_aff[i])
            vi = {ci.u, ci.v}
            for k in range(i + 1, len(joint_aff)):
                ck = state.constraint(joint_aff[k])
                if vi & {ck.u, ck.v}:
                    adj_e[joint_aff[i]].add(joint_aff[k])
                    adj_e[joint_aff[k]].add(joint_aff[i])
        seen = {joint_aff[0]}
        stack = [joint_aff[0]]
        while stack:
            cur = stack.pop()
            for nxt in adj_e[cur]:
                if nxt not in seen:
                    seen.add(nxt)
                    stack.append(nxt)
        joint_connected = (len(seen) == len(joint_aff))

    by_policy: dict[str, Any] = {}
    for pname in policies:
        pol = AcceptancePolicy(pname, tol=DEFAULT_STRICT_TOL)
        acc_a_ind = pol.decide(ev_a0).accepted
        acc_b_ind = pol.decide(ev_b0).accepted
        acc_joint = pol.decide(ev_j).accepted

        # Sequence A -> B
        seq_ab_both = False
        if acc_a_ind:
            st_after_a = state.with_updates(mode_updates=prop_a.mode_updates, transport_updates=prop_a.transport_updates)
            ev_b_after_a = pev.evaluate(st_after_a, prop_b, ignore_state_memory=True)
            seq_ab_both = pol.decide(ev_b_after_a).accepted

        # Sequence B -> A
        seq_ba_both = False
        if acc_b_ind:
            st_after_b = state.with_updates(mode_updates=prop_b.mode_updates, transport_updates=prop_b.transport_updates)
            ev_a_after_b = pev.evaluate(st_after_b, prop_a, ignore_state_memory=True)
            seq_ba_both = pol.decide(ev_a_after_b).accepted

        # D1 minimality check: joint is NOT minimal under `pname` if either sequential decomposition A->B or B->A succeeds!
        d1_minimal = acc_joint and (not seq_ab_both) and (not seq_ba_both)

        by_policy[pname] = {
            "A_independent": acc_a_ind,
            "B_independent": acc_b_ind,
            "seq_A_then_B_complete": seq_ab_both,
            "seq_B_then_A_complete": seq_ba_both,
            "joint_atomic": acc_joint,
            "d1_minimal_irreducible_under_policy": d1_minimal,
        }

    return {
        "joint_label": prop_joint.label,
        "joint_affected_support_connected": joint_connected,
        "A_delta_L": ev_a0.net_resolved_mismatch_delta_L,
        "B_delta_L": ev_b0.net_resolved_mismatch_delta_L,
        "joint_B": ev_j.resolved_benefit_B,
        "joint_R": ev_j.resolved_generated_R,
        "joint_delta_L": ev_j.net_resolved_mismatch_delta_L,
        "by_policy": by_policy,
    }


def run_experiment_c_atomicity_and_composition() -> dict[str, Any]:
    """
    Section 6 — Experiment C: Compares atomic joint events against constituent
    independent evaluations and all sequential permutations across 5 minimal cases:
      - CW1a: Two-mode barrier on P4 (`a - u - v - b`): neither constituent admissible,
              joint admissible under ALL policies (`D1-minimal irreducible two-mode event`).
      - CW1b: Joint mode + transport barrier (`a - u - v`): neither constituent admissible,
              joint admissible under ALL policies (`D1-minimal irreducible mode+transport event`).
      - CW2:  Sequential order-dependent (`BW1` `hub -> north` then `u1 -> 45 deg`):
              `A -> B` succeeds while `B -> A` fails; AND `R2_natural_written_veto_B1`
              accepts `A -> B` sequentially while REJECTING `(A + B)` atomically!
      - CW3:  Mutual interference / overshoot (`u(+e0) - v(-e0)`): both `A` and `B`
              independently admissible, while joint `(A + B)` is inadmissible (`Delta L = 0`).
      - CW4:  Disjoint subsidy bundle: admissible `A` bundled with unrelated harmful `B`;
              accepted by sum policies (`P1, P2, R1`) via cross-subsidy, rejected by
              participant veto (`R2, R5`) and by connected-support / D1-minimality filtration.
    """
    cases: dict[str, Any] = {}

    # CW1a: Two-mode barrier on P_4 (`a - u - v - b` with slight 10-deg tilt on `a, b` so single moves strictly worsen!)
    ang10 = math.radians(10.0)
    st_cw1a = RelationalState(
        2,
        {
            "a": [-math.cos(ang10), math.sin(ang10)],
            "u": [1.0, 0.0],
            "v": [1.0, 0.0],
            "b": [-math.cos(ang10), -math.sin(ang10)],
        },
        [
            RelationalConstraint("e_au", "a", "u", 2, sign_bit=0),
            RelationalConstraint("e_uv", "u", "v", 2, sign_bit=0),
            RelationalConstraint("e_vb", "v", "b", 2, sign_bit=0),
        ],
    )
    pa_1a = ProposedEvent("SINGLE_MODE", initiating_vertices=("u",), mode_updates={"u": [-1.0, 0.0]}, label="CW1a_u")
    pb_1a = ProposedEvent("SINGLE_MODE", initiating_vertices=("v",), mode_updates={"v": [-1.0, 0.0]}, label="CW1a_v")
    pj_1a = ProposedEvent(
        "TWO_MODE",
        initiating_vertices=("u", "v"),
        declared_participants=("u", "v"),
        mode_updates={"u": [-1.0, 0.0], "v": [-1.0, 0.0]},
        label="CW1a_synergistic_two_mode_barrier",
    )
    cases["CW1a_two_mode_synergistic_barrier"] = _evaluate_composition_case(st_cw1a, pa_1a, pb_1a, pj_1a)

    # CW1b: Joint mode + transport barrier (`a - u - v`, `a` tilted 10 deg from `-e_0`)
    st_cw1b = RelationalState(
        2,
        {
            "a": [-math.cos(ang10), math.sin(ang10)],
            "u": [1.0, 0.0],
            "v": [1.0, 0.0],
        },
        [
            RelationalConstraint("e_au", "a", "u", 2, sign_bit=0),
            RelationalConstraint("e_uv", "u", "v", 2, sign_bit=0),
        ],
    )
    pa_1b = ProposedEvent("SINGLE_MODE", initiating_vertices=("u",), mode_updates={"u": [-1.0, 0.0]}, label="CW1b_u")
    pb_1b = ProposedEvent(
        "SINGLE_TRANSPORT", initiating_vertices=("u", "v"), initiating_constraints=("e_uv",), transport_updates={"e_uv": 1}, label="CW1b_flip"
    )
    pj_1b = ProposedEvent(
        "JOINT_MODE_TRANSPORT",
        initiating_vertices=("u", "v"),
        initiating_constraints=("e_uv",),
        declared_participants=("u", "v"),
        mode_updates={"u": [-1.0, 0.0]},
        transport_updates={"e_uv": 1},
        label="CW1b_synergistic_mode_and_transport",
    )
    cases["CW1b_mode_and_transport_synergy"] = _evaluate_composition_case(st_cw1b, pa_1b, pb_1b, pj_1b)

    # CW2: Sequential order dependence & veto divergence (`BW1`: `hub -> north` then `u1 -> 45 deg`)
    st_cw2 = RelationalState(
        2,
        {"hub": [1.0, 0.0], "u1": [1.0, 0.0], "u2": [1.0, 0.0], "u3": [-1.0, 0.0], "out1": [1.0, 0.0]},
        [
            RelationalConstraint("e_h_u1", "hub", "u1", 2, sign_bit=0),
            RelationalConstraint("e_h_u2", "hub", "u2", 2, sign_bit=0),
            RelationalConstraint("e_h_u3", "hub", "u3", 2, sign_bit=0),
            RelationalConstraint("e_u1_out1", "u1", "out1", 2, sign_bit=0),
        ],
    )
    d45 = [1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0)]
    pa_2 = ProposedEvent("SINGLE_MODE", initiating_vertices=("hub",), mode_updates={"hub": [0.0, 1.0]}, label="CW2_A_hub")
    pb_2 = ProposedEvent("SINGLE_MODE", initiating_vertices=("u1",), mode_updates={"u1": d45}, label="CW2_B_u1")
    pj_2 = ProposedEvent(
        "TWO_MODE",
        initiating_vertices=("hub", "u1"),
        declared_participants=("hub", "u1"),
        mode_updates={"hub": [0.0, 1.0], "u1": d45},
        label="CW2_order_dependent_and_veto_divergent",
    )
    cases["CW2_order_dependent_and_veto_divergent"] = _evaluate_composition_case(st_cw2, pa_2, pb_2, pj_2)

    # CW3: Mutual interference / overshoot (`u(+e0) - v(-e0)` simultaneous swap)
    st_cw3 = RelationalState(
        2,
        {"u": [1.0, 0.0], "v": [-1.0, 0.0]},
        [RelationalConstraint("e_uv", "u", "v", 2, sign_bit=0)],
    )
    pa_3 = ProposedEvent("SINGLE_MODE", initiating_vertices=("u",), mode_updates={"u": [-1.0, 0.0]}, label="CW3_A_u")
    pb_3 = ProposedEvent("SINGLE_MODE", initiating_vertices=("v",), mode_updates={"v": [1.0, 0.0]}, label="CW3_B_v")
    pj_3 = ProposedEvent(
        "TWO_MODE",
        initiating_vertices=("u", "v"),
        declared_participants=("u", "v"),
        mode_updates={"u": [-1.0, 0.0], "v": [1.0, 0.0]},
        label="CW3_admissible_constituents_inadmissible_joint",
    )
    cases["CW3_admissible_constituents_inadmissible_joint"] = _evaluate_composition_case(st_cw3, pa_3, pb_3, pj_3)

    # CW4: Disjoint subsidy bundle (`u1 - u2` resolving `2 -> 0` bundled with disconnected `z1 - z2` worsening `0 -> 0.5`)
    st_cw4 = RelationalState(
        2,
        {"u1": [1.0, 0.0], "u2": [-1.0, 0.0], "z1": [1.0, 0.0], "z2": [1.0, 0.0]},
        [
            RelationalConstraint("e_u", "u1", "u2", 2, sign_bit=0),
            RelationalConstraint("e_z", "z1", "z2", 2, sign_bit=0),
        ],
    )
    pa_4 = ProposedEvent("SINGLE_MODE", initiating_vertices=("u1",), mode_updates={"u1": [-1.0, 0.0]}, label="CW4_A_resolve")
    pb_4 = ProposedEvent("SINGLE_MODE", initiating_vertices=("z1",), mode_updates={"z1": [0.5, math.sqrt(3.0) / 2.0]}, label="CW4_B_harm")
    pj_4 = ProposedEvent(
        "TWO_MODE",
        initiating_vertices=("u1", "z1"),
        declared_participants=("u1", "z1"),
        mode_updates={"u1": [-1.0, 0.0], "z1": [0.5, math.sqrt(3.0) / 2.0]},
        label="CW4_disjoint_subsidy_bundle",
    )
    cases["CW4_disjoint_subsidy_bundle"] = _evaluate_composition_case(st_cw4, pa_4, pb_4, pj_4)

    return {"composition_cases": cases}
