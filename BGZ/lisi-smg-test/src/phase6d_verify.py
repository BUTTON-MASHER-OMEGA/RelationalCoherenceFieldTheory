"""Generate Phase 6D local four-carrier artifacts."""

from __future__ import annotations

import json
from pathlib import Path

from .phase6d_local_four import build_local_four_analysis


ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    payloads = build_local_four_analysis(ROOT)
    names = (
        "local_four_configuration_space.json",
        "local_four_orbits.json",
        "local_four_lattice.json",
    )
    for name, payload in zip(names, payloads, strict=True):
        (ROOT / "artifacts" / name).write_text(
            json.dumps(payload, indent=2) + "\n", encoding="utf-8"
        )
    space, orbits, lattice = payloads
    print(
        json.dumps(
            {
                "raw_configurations": space["raw_configuration_count"],
                "local_group": space["local_symmetry"]["group_type"],
                "local_group_order": space["local_symmetry"]["restricted_image_order"],
                "configuration_orbits": orbits["orbit_count"],
                "occupancy_two_orbits": space["occupancy_two"]["orbit_count"],
                "orbit_poset_is_lattice": lattice["orbit_poset"]["is_lattice"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
