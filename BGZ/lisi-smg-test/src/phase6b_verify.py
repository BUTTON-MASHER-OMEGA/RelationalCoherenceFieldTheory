"""Generate the three Phase 6B exploratory artifacts."""

from __future__ import annotations

import json
from pathlib import Path

from .phase6b_refinement import build_refinement_analysis


ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    refinement, extensions, discriminators = build_refinement_analysis(ROOT)
    outputs = {
        "refinement_space.json": refinement,
        "admissible_extensions.json": extensions,
        "minimal_discriminators.json": discriminators,
    }
    for name, payload in outputs.items():
        (ROOT / "artifacts" / name).write_text(
            json.dumps(payload, indent=2) + "\n", encoding="utf-8"
        )
    print(
        json.dumps(
            {
                "generation_action": refinement["mathematically_required"]["generation_partition"]["induced_action_type"],
                "compatible_size4_refinements": len(extensions["generation_refinement_paths"]),
                "section_choices": refinement["design_freedom"]["one_pair_per_generation_sections"]["choice_count"],
                "section_orbits": refinement["design_freedom"]["one_pair_per_generation_sections"]["verified_action_orbit_count"],
                "intrinsic_3_plus_1": discriminators["three_plus_one_classification"]["intrinsic"]["status"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
