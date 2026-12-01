"""Generate the read-only Phase 6 comparison artifacts."""

from __future__ import annotations

import json
from pathlib import Path

from .phase6_compare import build_comparison


ROOT = Path(__file__).resolve().parents[1]
ARTIFACTS = ROOT / "artifacts"


def main() -> None:
    interface_map, preservation_table, unmatched = build_comparison(ROOT)
    outputs = {
        "interface_map.json": interface_map,
        "preservation_table.json": preservation_table,
        "unmatched_structures.json": unmatched,
    }
    for filename, payload in outputs.items():
        (ARTIFACTS / filename).write_text(
            json.dumps(payload, indent=2) + "\n", encoding="utf-8"
        )
    print(
        json.dumps(
            {
                "overall_verdict": interface_map["overall_verdict"],
                "interfaces": {
                    name: record["classification"]
                    for name, record in interface_map["interfaces"].items()
                },
                "preservation_classifications": preservation_table[
                    "classification_counts"
                ],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
