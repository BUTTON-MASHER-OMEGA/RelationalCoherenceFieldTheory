# Phase 4M independent check | Step-size carryover

Withdraw the Phase 4L interpretation of preparation as emergent collective resistance. Neon found strong dependence on the integration scheme. I independently isolated one factor in the original Codex implementation.

Replayed all 16 original validation seeds, both role assignments, 0 and 4 versus 32 preparation sweeps, and each disconnected twin. Retained original prepared states, normalized gradient, local loss, step backtracking, update orders, links and eight contact sweeps. Baseline drift agrees with the archived table within 1e-16. In the intervention only, reset every module's proposed step to 0.1 at each contact sweep, for both coupled and isolated runs. Original code reset at branch entry only.

| Short preparation | Step carryover | Median short shift | Median 32 shift | 32 shifted less | 32 showed more internal distortion |
|---|---|---:|---:|---:|---:|
| 0 | Yes | .1817 | .0489 | 16/16 | 12/16 |
| 0 | No | .1606 | .2071 | 2/16 | 5/16 |
| 4 | Yes | .1984 | .0515 | 16/16 | 12/16 |
| 4 | No | .1902 | .2015 | 7/16 | 9/16 |

Counts compare role averages within each seed. The original effect depends materially on the step-size state built during contact. Phase 4L did clear optimizer history at branch boundaries but that did not eliminate its effect within the encounter. The new rule is a diagnostic control, not a proposed physical law. This result does not test every mechanism for relational inertia.

The common rigid rotation leaves all internal dot products unchanged. That excludes a restoring preference from this internal score alone. It does not exclude resistance to internal distortion or establish any general impossibility for other dynamics. Retain static geometry. Treat sweep counts and transient response claims from the same solver as algorithm-specific pending matched controls.

Run python -B check.py with the existing Phase 4L sources and validation.csv. Raw paired measurements are in step_check.csv.
