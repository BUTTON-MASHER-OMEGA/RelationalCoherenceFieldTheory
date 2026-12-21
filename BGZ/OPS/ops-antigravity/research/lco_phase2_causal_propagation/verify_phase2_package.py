"""
Package Integrity, Scope-Boundary Cleanliness, and Reproducibility Manifest
Verifier for LCO Phase 2 (`verify_phase2_package.py`).
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import re
import sys
sys.dont_write_bytecode = True

import numpy as np

ROOT_DIR = Path(__file__).resolve().parent
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

from lco_p2_core.evaluator import ProposedEvent, ProposedEventEvaluator
from lco_p2_core.profiles import DEFAULT_STRICT_TOL, AcceptanceProfile
from lco_p2_core.state import MemoryRecord, RelationalConstraint, RelationalState


REQUIRED_FILES: tuple[str, ...] = (
    "README.md",
    "FINAL_REPORT.md",
    "UPSTREAM_CONTRACT_INVENTORY.md",
    "IMPLEMENTATION_CORRECTIONS.md",
    "CAUSAL_WITNESSES.md",
    "NEGATIVE_RESULTS.md",
    "ASSUMPTIONS_AND_OPEN_QUESTIONS.md",
    "run_phase2_experiments.py",
    "verify_phase2_package.py",
    "lco_p2_core/__init__.py",
    "lco_p2_core/state.py",
    "lco_p2_core/evaluator.py",
    "lco_p2_core/profiles.py",
    "lco_p2_core/preflight_reproduction.py",
    "lco_p2_core/counterfactual_harness.py",
    "lco_p2_core/experiments_ab.py",
    "lco_p2_core/experiments_cd.py",
    "lco_p2_core/experiments_efg.py",
    "lco_p2_core/plotting.py",
    "tests/test_preflight_regressions.py",
    "tests/test_phase2_experiments.py",
    "fixtures/minimal_positive_and_negative_witnesses.json",
    "results/preflight_summary.json",
    "results/experiment_ab_summary.json",
    "results/experiment_cd_summary.json",
    "results/experiment_efg_summary.json",
    "results/negative_controls_summary.json",
    "results/matched_branch_traces.jsonl.gz",
    "figures/fig1_exp_ab_counterfactual_and_witnesses.png",
    "figures/fig2_exp_c_causal_chains_and_skip_forks.png",
    "figures/fig3_exp_d_receiving_structure_and_reorientation.png",
    "figures/fig4_exp_ef_profiles_memory_and_regional_shells.png",
    "figures/fig5_exp_g_scheduling_trees_and_recurrence.png",
)

FORBIDDEN_CODE_PATTERNS: tuple[str, ...] = (
    r"\b600[-_ ]?cell\b",
    r"\b120[-_ ]?cell\b",
    r"\b24[-_ ]?cell\b",
    r"\bX15\b",
    r"\bX40\b",
    r"\bhopf\b",
    r"\bquark\b",
    r"\blepton\b",
    r"\brecruit_edge\b",
    r"\badd_constraint\b",
)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_and_write_manifest(write_manifest: bool = True) -> dict:
    # 1. Check required files exist and are non-empty
    missing = [rel for rel in REQUIRED_FILES if not (ROOT_DIR / rel).is_file() or (ROOT_DIR / rel).stat().st_size == 0]
    if missing:
        raise FileNotFoundError(f"Missing or empty required deliverables: {missing}")

    # 2. Check zero __pycache__ or .pyc pollution inside package
    pycache_hits = list(ROOT_DIR.rglob("__pycache__")) + list(ROOT_DIR.rglob("*.pyc"))
    if pycache_hits:
        raise RuntimeError(f"Bytecode cache pollution found: {pycache_hits}")

    # 3. Verify zero forbidden geometry/recruitment identifiers in all lco_p2_core & test Python modules
    py_files = sorted(list((ROOT_DIR / "lco_p2_core").glob("*.py")) + list((ROOT_DIR / "tests").glob("*.py")) + [ROOT_DIR / "run_phase2_experiments.py"])
    for pyf in py_files:
        txt = pyf.read_text(encoding="utf-8")
        for pat in FORBIDDEN_CODE_PATTERNS:
            if re.search(pat, txt, flags=re.IGNORECASE):
                raise ValueError(f"Forbidden geometry/recruitment token {pat!r} found in {pyf.name}")

    # 4. Deterministic replay of saved positive & negative fixtures
    fx = json.loads((ROOT_DIR / "fixtures" / "minimal_positive_and_negative_witnesses.json").read_text(encoding="utf-8"))
    pev = ProposedEventEvaluator()
    p1 = AcceptanceProfile("P1_initiating_B1", tol=DEFAULT_STRICT_TOL)
    for wname in ("BW0_K3_minimal_graph", "BW0_P4_minimal_tree", "BW1_star_tail_cardinal_seed"):
        item = fx["positive_witnesses"][wname]
        sd = item["initial_state"]
        st = RelationalState(
            mode_dim=sd["mode_dim"],
            modes={k: np.array(v, dtype=np.float64) for k, v in sd["modes"].items()},
            constraints=[
                RelationalConstraint(c["cid"], c["u"], c["v"], sd["mode_dim"], u_to_v=np.array(c["u_to_v"], dtype=np.float64))
                for c in sd["constraints"]
            ],
            memory={
                k: MemoryRecord(anchor=np.array(m["anchor"]), gamma=m["gamma"], provenance=m["provenance"])
                for k, m in sd["memory"].items()
            },
        )
        sp = ProposedEvent("SINGLE_MODE", mode_updates={k: np.array(v) for k, v in item["seed_mode_updates"].items()})
        np_upd = ProposedEvent("SINGLE_MODE", mode_updates={k: np.array(v) for k, v in item["next_mode_updates"].items()})
        ev_s0 = pev.evaluate(st, sp, ignore_state_memory=True)
        assert p1.decide(ev_s0).accepted and ev_s0.net_resolved_mismatch_delta_L > DEFAULT_STRICT_TOL
        st_c = st.with_updates(mode_updates=sp.mode_updates)
        assert p1.decide(pev.evaluate(st_c, np_upd, ignore_state_memory=True)).accepted is True
        assert p1.decide(pev.evaluate(st, np_upd, ignore_state_memory=True)).accepted is False

    # 5. Build or verify SHA-256 manifest
    manifest_path = ROOT_DIR / "reproducibility_manifest.json"
    all_files = sorted(
        p.relative_to(ROOT_DIR).as_posix()
        for p in ROOT_DIR.rglob("*")
        if p.is_file() and p.name != "reproducibility_manifest.json"
    )
    file_hashes = {rel: _sha256(ROOT_DIR / rel) for rel in all_files}
    manifest_obj = {
        "package": "lco_phase2_causal_propagation",
        "file_count_excluding_manifest": len(file_hashes),
        "sha256_by_file": file_hashes,
    }
    if write_manifest or not manifest_path.exists():
        manifest_path.write_text(json.dumps(manifest_obj, indent=2) + "\n", encoding="utf-8")
    else:
        saved = json.loads(manifest_path.read_text(encoding="utf-8"))
        if saved["sha256_by_file"] != file_hashes:
            raise RuntimeError("Manifest SHA-256 mismatch detected!")

    print(
        f"VERIFIED OK: {len(file_hashes)} files hashed, 0 forbidden tokens, "
        f"0 bytecode caches, deterministic witness fixtures verified."
    )
    return manifest_obj


if __name__ == "__main__":
    verify_and_write_manifest(write_manifest=("--check-only" not in sys.argv))
