"""
Package Reproducibility & Manifest Verifier for LCO Phase 3B (`verify_phase3b_package.py`).

Usage:
  - Generate/refresh `reproducibility_manifest.json` and verify all hashes + ledger replay:
        python -B verify_phase3b_package.py
  - Read-only audit check (never modifies any file; ideal for mirror verification):
        python -B verify_phase3b_package.py --check-only
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys
sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from lco_p3b_core.operators import load_episodes_jsonl_gz, replay_episode_ledger

MANIFEST_NAME = "reproducibility_manifest.json"

REQUIRED_DOCS = [
    "README.md",
    "PROTOCOL_PREREGISTRATION.md",
    "FINAL_REPORT.md",
    "RESULT_TABLES.md",
    "SENSITIVITY_AND_CONTROLS.md",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_package_files(root: Path) -> list[Path]:
    files: list[Path] = []
    for p in sorted(root.rglob("*")):
        if p.is_dir():
            continue
        rel_parts = p.relative_to(root).parts
        if any(part.startswith(".") or part == "__pycache__" for part in rel_parts):
            continue
        if p.name == MANIFEST_NAME:
            continue
        files.append(p)
    return files


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check-only", action="store_true", help="Verify existing manifest without writing.")
    args = parser.parse_args()

    for doc in REQUIRED_DOCS:
        p = ROOT / doc
        if not p.is_file() or p.stat().st_size < 200:
            raise FileNotFoundError(f"Missing or incomplete required document: {doc}")

    ledger_path = ROOT / "results" / "phase3b_replayable_ledger.jsonl.gz"
    eps = load_episodes_jsonl_gz(ledger_path)
    for ep in eps:
        rep = replay_episode_ledger(ep)
        if not (rep["initial_sha_verified"] and rep["final_sha_verified"]):
            raise RuntimeError(f"Ledger replay failed for {ep['episode_id']}")

    files = collect_package_files(ROOT)
    computed = {
        p.relative_to(ROOT).as_posix(): {
            "sha256": sha256_file(p),
            "bytes": p.stat().st_size,
        }
        for p in files
    }

    manifest_path = ROOT / MANIFEST_NAME
    if args.check_only:
        if not manifest_path.is_file():
            raise FileNotFoundError(f"{MANIFEST_NAME} does not exist.")
        recorded = json.loads(manifest_path.read_text(encoding="utf-8"))["files"]
        if set(recorded.keys()) != set(computed.keys()):
            diff_a = sorted(set(recorded.keys()) - set(computed.keys()))
            diff_b = sorted(set(computed.keys()) - set(recorded.keys()))
            raise RuntimeError(f"File set mismatch: missing={diff_a}, extra={diff_b}")
        for rel_k, info in computed.items():
            if recorded[rel_k]["sha256"] != info["sha256"]:
                raise RuntimeError(f"SHA-256 mismatch on {rel_k}")
        print(f"Manifest check-only PASSED: {len(computed)} files & {len(eps)} replayed ledgers verified.")
        return

    payload = {
        "package": "lco_phase3b_variable_adjacency",
        "file_count": len(computed),
        "replayed_ledger_episodes": len(eps),
        "files": computed,
    }
    manifest_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"Wrote {MANIFEST_NAME} ({len(computed)} files hashed, {len(eps)} ledgers replayed bit-exact).")


if __name__ == "__main__":
    main()
