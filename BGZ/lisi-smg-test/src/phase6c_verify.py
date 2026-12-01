"""Generate Phase 6C configuration-space artifacts."""

from __future__ import annotations

import json
from pathlib import Path

from .phase6c_configurations import build_configuration_analysis


ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    payloads = build_configuration_analysis(ROOT)
    names = (
        "configuration_space.json",
        "configuration_orbits.json",
        "configuration_lattice.json",
        "configuration_invariants.json",
    )
    for name, payload in zip(names, payloads, strict=True):
        (ROOT / "artifacts" / name).write_text(
            json.dumps(payload, indent=2) + "\n", encoding="utf-8"
        )
    space, orbits, lattice, invariants = payloads
    print(
        json.dumps(
            {
                "raw_configurations": space["raw_configuration_count"],
                "configuration_orbits": space["orbit_count"],
                "orbit_sizes_sum": orbits["burnside_check"]["sum_of_orbit_sizes"],
                "orbit_poset_is_lattice": lattice["orbit_poset"]["is_lattice"],
                "coarse_signature_complete": invariants["coarse_structural_signature"]["is_complete"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
