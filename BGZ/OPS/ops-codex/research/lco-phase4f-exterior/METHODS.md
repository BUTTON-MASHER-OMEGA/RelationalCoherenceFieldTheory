## How to read the test

The two inputs are the same 120 points divided into five rigid 24-cells in two different ways. A right-handed versus left-handed organization supplies the bit. Rotating the entire experiment by a proper SO(4) rotation preserves it. A reflection reverses it. This requires an orientation convention. It is not an invariant available to every possible projection.

For each fresh seed (810–825), the exterior of 19 modules evolves alone for 56 sweeps. Its 4-neighbor ring and the 5-module core clique then follow Carbon's increasing contact schedule. All six directions remain available throughout, without directional memory. Each sweep uses the Phase 4E local overlap score and backtracking update. The core and exterior have all 95 possible cross contacts at sweeps 37–76, followed by gradual disconnection. There is no cross contact after sweep 112.

At sweep 56 an identical copy of the exposed core continues in two conditions. Continuous retains the exterior. Late replaces it with an exterior evolved separately for the same time, starting from the same pre-relaxed state. The late exterior first observes the core at sweep 57, with 20 sweeps of full contact still to go. The disconnected control stays separate throughout. All arms reset the optimizer's step sizes at 57. The late arm changes the exterior state as well as exposure history. It tests whether a previously unexposed exterior can pick up the bit, without isolating a unique physical mechanism.

The fixed decoder takes the sign of right minus left stabilizer agreement, averaged over every pair of exterior modules. It sees one exterior alone, without the core, trial label, paired twin or prior history. Zero gets half credit. The preregistered primary endpoint is the late exterior at sweep 192, after 80 isolated sweeps. The threshold is at least 75% correct and a two-sided cluster flip p below 0.05. All other comparisons are descriptive. Each seed contributes two inputs and their two physically rerun mirror partners. They count together in all 65,536 joint label swaps across 16 seeds. Mirrored trajectories add no independent backgrounds. The test assumes within-cluster label exchangeability under the null.

## Audit trail

Run in this folder with Python, NumPy, NetworkX and threadpoolctl. The Carbon dependency is [model_dynamics.py](../../../ops-antigravity/research/lco_phase4e_information/model_dynamics.py). The run uses one numerical thread.

~~~powershell
python -B run.py
python -B analyze.py
python -B bias.py
~~~

The runner resumes complete seed files. For a full rerun use a fresh sibling directory with the scripts and PLAN.md. run.json records source hashes and versions. Each seed archive stores initial and checkpoint states, with shared prefixes for the two exposed branches. Analysis verifies the hash commitments, identical initial point sets, rigidity, exact paired disconnection, peak fork equality, and a second chirality calculation with a different reference vertex. Geometry flags use Carbon's dot spectrum and 3+2 pair-angle tolerances. The primary test uses the sign alone. observations.csv contains individual reads, summary.csv the paired tests, and bias.csv an exploratory comparison of the pre-contact and final signs.
