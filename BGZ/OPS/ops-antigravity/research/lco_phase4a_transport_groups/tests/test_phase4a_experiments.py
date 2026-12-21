"""
Automated Experiment, Non-Teleology, Checkpoint-Resume, & Witness-Replay Tests
(`tests/test_phase4a_experiments.py`).
"""

from __future__ import annotations

import ast
import gzip
import json
from pathlib import Path
import sys
sys.dont_write_bytecode = True

PACKAGE_ROOT = Path(__file__).resolve().parents[1]
if str(PACKAGE_ROOT) not in sys.path:
    sys.path.insert(0, str(PACKAGE_ROOT))

from lco_p4a_core.experiment_runner import (
    Phase4AArmSpec,
    build_all_phase4a_arm_specs,
    execute_phase4a_arm,
    run_all_phase4a_arms_with_checkpoints,
)
from lco_p4a_core.lco_operators import replay_witness_trace


def test_strict_operational_non_teleology_in_state_and_operators() -> None:
    """
    Verify that `state.py` and `lco_operators.py` never import `holonomy_diagnostics`
    or `networkx` and contain zero group-order, 600-cell, or golden-ratio references.
    """
    forbidden_imports = {"holonomy_diagnostics", "networkx"}
    forbidden_substrings = (
        "600-cell",
        "600cell",
        "sixhundredcell",
        "icosahedr",
        "ordinary_order",
        "enlarged_order",
        "quotient_order",
        "ambientgrouptable",
        "1.618",
        "golden",
        "evaluate_state_loop_group",
        "evaluate_subgroup_diagnostics",
    )

    for rel in ("lco_p4a_core/state.py", "lco_p4a_core/lco_operators.py"):
        src = (PACKAGE_ROOT / rel).read_text(encoding="utf-8")
        tree = ast.parse(src, filename=rel)
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    for bad in forbidden_imports:
                        assert bad not in alias.name, f"Forbidden import {alias.name} in {rel}"
            elif isinstance(node, ast.ImportFrom):
                mod = node.module or ""
                for bad in forbidden_imports:
                    assert bad not in mod, f"Forbidden from-import {mod} in {rel}"

        lower_src = src.lower()
        for tok in forbidden_substrings:
            assert tok not in lower_src, f"Forbidden teleological token {tok!r} found in {rel}"


def test_completed_arms_checkpoints_and_resume_idempotence() -> None:
    specs = build_all_phase4a_arm_specs()
    assert len(specs) == 218

    ckpt_dir = PACKAGE_ROOT / "checkpoints"
    assert ckpt_dir.is_dir()
    for sp in specs:
        assert (ckpt_dir / f"{sp.arm_id}.json").is_file(), f"Missing checkpoint for {sp.arm_id}"

    # Verify `--resume` loads all 218 checkpoints with zero re-execution
    resumed_bundle = run_all_phase4a_arms_with_checkpoints(PACKAGE_ROOT, resume=True)
    ce = resumed_bundle["summary"]["checkpoint_execution"]
    assert ce["total_arms"] == 218
    assert ce["executed_this_run"] == 0
    assert ce["loaded_from_checkpoints"] == 218


def test_all_recorded_witness_traces_replay_bit_exact_and_deterministic_arm_hash() -> None:
    wit_gz = PACKAGE_ROOT / "results" / "phase4a_witness_traces.jsonl.gz"
    assert wit_gz.is_file()

    replayed_ids = []
    with gzip.open(wit_gz, "rt", encoding="utf-8") as gz:
        for line in gz:
            if not line.strip():
                continue
            payload = json.loads(line)
            chk = replay_witness_trace(payload)
            assert chk["initial_sha_verified"], f"Initial SHA mismatch in {chk['arm_id']}"
            assert chk["final_sha_verified"], f"Final SHA mismatch in {chk['arm_id']}"
            replayed_ids.append(chk["arm_id"])

    assert len(replayed_ids) >= 16

    # Re-run one driven 2I arm fresh and verify bit-exact final SHA-256 against checkpoint
    target_id = "prim_K4_4V_G5_binary_icosahedral_2I_s101_driven"
    saved = json.loads((PACKAGE_ROOT / "checkpoints" / f"{target_id}.json").read_text(encoding="utf-8"))
    fresh_res, _ = execute_phase4a_arm(Phase4AArmSpec(**saved["result"]["spec"]))
    assert fresh_res["final_state_sha256"] == saved["result"]["final_state_sha256"]


def test_frozen_censuses_accessibility_and_figures_present() -> None:
    all_arms = json.loads((PACKAGE_ROOT / "results" / "phase4a_all_arms.json").read_text(encoding="utf-8"))
    assert len(all_arms) == 218

    n_with_critical = 0
    for arm in all_arms:
        fc = arm["frozen_censuses"]
        assert fc["initial"]["n_elementary_candidates"] >= 6
        assert fc["final"]["n_elementary_candidates"] >= 6
        if fc["critical"] is not None:
            n_with_critical += 1
        wa = arm["walk_accessibility_initial"]
        assert wa["inverse_steps_counted"] is True
        assert wa["operational_accessibility_status"].startswith("OPEN")

    assert n_with_critical > 50

    for fname in (
        "fig1_carrier_wedge_anatomy_and_walk_accessibility.png",
        "fig2_primary_grid_survival_by_group_and_carrier.png",
        "fig3_driven_response_and_diagnostic_blind_control.png",
        "fig4_2I_survival_mechanisms_and_controls.png",
    ):
        fpath = PACKAGE_ROOT / "figures" / fname
        assert fpath.is_file(), f"Missing figure {fname}"
        assert fpath.stat().st_size > 20_000, f"Unexpectedly small figure {fname}"
