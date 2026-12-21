"""
Package Integrity, Scope-Boundary Cleanliness, and Reproducibility Manifest
Verifier for LCO Phase 3 (`verify_phase3_package.py`).
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import re
import sys
sys.dont_write_bytecode = True

ROOT_DIR = Path(__file__).resolve().parent
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))


REQUIRED_DELIVERABLE_DOCS: tuple[str, ...] = (
    "README.md",
    "FINAL_REPORT.md",
    "IMPLEMENTATION_CORRECTIONS.md",
    "EVENT_PARTICIPATION.md",
    "ADMISSIBILITY_SEMANTICS.md",
    "ATOMIC_EVENT_COMPOSITION.md",
    "PROPOSAL_GRAMMAR_AND_COMPETITION.md",
    "DYNAMIC_ACCOMMODATION.md",
    "DENSITY_GAMMA_RESPONSE.md",
    "PERSISTENCE_DIAGNOSTICS.md",
    "ROTATIONAL_ACCOMMODATION.md",
    "MATHEMATICAL_RESULTS.md",
    "NEGATIVE_RESULTS.md",
    "ASSUMPTIONS_AND_OPEN_QUESTIONS.md",
    "UPSTREAM_CONTRACT_INVENTORY.md",
)

REQUIRED_CODE_AND_DATA: tuple[str, ...] = (
    "run_phase3_experiments.py",
    "verify_phase3_package.py",
    "lco_p3_core/__init__.py",
    "lco_p3_core/state.py",
    "lco_p3_core/evaluator.py",
    "lco_p3_core/policies.py",
    "lco_p3_core/preflight.py",
    "lco_p3_core/experiments_abc.py",
    "lco_p3_core/experiments_de.py",
    "lco_p3_core/experiments_fgh.py",
    "lco_p3_core/analytical_and_controls.py",
    "lco_p3_core/plotting.py",
    "tests/test_preflight_phase3.py",
    "tests/test_phase3_experiments.py",
    "fixtures/phase3_minimal_witnesses_and_topologies.json",
    "results/preflight_summary.json",
    "results/experiment_abc_summary.json",
    "results/experiment_de_summary.json",
    "results/experiment_fgh_summary.json",
    "results/analytical_and_negative_controls.json",
    "results/phase3_event_and_disturbance_traces.jsonl.gz",
    "figures/fig1_event_anatomy_and_acceptance_semantics.png",
    "figures/fig2_proposal_grammar_vs_admissibility.png",
    "figures/fig3_repeated_disturbance_and_accommodation.png",
    "figures/fig4_density_connectivity_gamma_maps.png",
    "figures/fig5_persistence_diagnostics_and_recovery.png",
    "figures/fig6_rotational_accommodation_and_resolution.png",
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
    all_req = REQUIRED_DELIVERABLE_DOCS + REQUIRED_CODE_AND_DATA
    missing = [rel for rel in all_req if not (ROOT_DIR / rel).is_file() or (ROOT_DIR / rel).stat().st_size == 0]
    if missing:
        raise FileNotFoundError(f"Missing or empty required Phase 3 deliverables: {missing}")

    caches = list(ROOT_DIR.rglob("__pycache__")) + list(ROOT_DIR.rglob("*.pyc"))
    if caches:
        raise RuntimeError(f"Bytecode cache pollution detected: {caches}")

    py_files = sorted(
        list((ROOT_DIR / "lco_p3_core").glob("*.py"))
        + list((ROOT_DIR / "tests").glob("*.py"))
        + [ROOT_DIR / "run_phase3_experiments.py"]
    )
    for pf in py_files:
        txt = pf.read_text(encoding="utf-8")
        for pat in FORBIDDEN_CODE_PATTERNS:
            if re.search(pat, txt, flags=re.IGNORECASE):
                raise ValueError(f"Forbidden token {pat!r} detected in {pf.name}")

    # Cross-check key saved JSON invariants so reports and saved artifacts never drift
    pf_json = json.loads((ROOT_DIR / "results" / "preflight_summary.json").read_text(encoding="utf-8"))
    assert pf_json["near_dependent_known_equivalent_certified"] == "40/40"
    assert pf_json["near_dependent_false_certified_inequivalences"] == 0
    assert pf_json["bw3_4stage_carrier_size"] == {"vertices": 32, "edges": 31}
    assert abs(pf_json["bw3_stage1_P1_delta_committed"] - (-0.140625)) < 1e-15

    nc_json = json.loads((ROOT_DIR / "results" / "analytical_and_negative_controls.json").read_text(encoding="utf-8"))
    assert nc_json["negative_controls"]["all_twenty_controls_passed"] is True

    manifest_path = ROOT_DIR / "reproducibility_manifest.json"
    all_files = sorted(
        p.relative_to(ROOT_DIR).as_posix()
        for p in ROOT_DIR.rglob("*")
        if p.is_file() and p.name != "reproducibility_manifest.json"
    )
    hashes = {rel: _sha256(ROOT_DIR / rel) for rel in all_files}
    manifest_obj = {
        "package": "lco_phase3_event_participation",
        "file_count_excluding_manifest": len(hashes),
        "sha256_by_file": hashes,
    }
    if write_manifest or not manifest_path.exists():
        manifest_path.write_text(json.dumps(manifest_obj, indent=2) + "\n", encoding="utf-8")
    else:
        saved = json.loads(manifest_path.read_text(encoding="utf-8"))
        if saved["sha256_by_file"] != hashes:
            raise RuntimeError("SHA-256 manifest mismatch detected!")

    print(
        f"VERIFIED OK: {len(hashes)} files hashed, all 15 Markdown docs + 6 figures + "
        f"20/20 negative controls + 40/40 near-dependent controls verified."
    )
    return manifest_obj


if __name__ == "__main__":
    verify_and_write_manifest(write_manifest=("--check-only" not in sys.argv))
