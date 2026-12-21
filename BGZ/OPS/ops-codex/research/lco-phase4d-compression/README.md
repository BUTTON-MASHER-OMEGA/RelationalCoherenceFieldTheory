# Phase 4D | Compression and release in a 24-module neighborhood

## What was tested

The operational meaning of constraint density in rcf/modules/temporal-interface/local-constraint-density.md is narrowing of admissible next modes. It is independent of LCO score. The memory parameter gamma is separate. The high-density events document in rcmt/modules/geometry_behavior treats the label as relative to a declared threshold. No conversion to energy or gravity is available. The two interventions below are experimental choices. Neither constitutes a black-hole or accelerator simulation.

The model holds 24 rigid 24-cells on a common unit 3-sphere. Each trial starts with independent left and right quaternion rotations. The graph determines which modules interact. A module minimizes its own mean plus variance over overlap exp(-8(1-dot)), with an empty slot per vertex, by attempting one backtracked turn per sweep. This reuses the Phase 4B heuristic. No material compression, module fusion, target feedback, R2 endpoint veto, or dynamic reassignment of module membership is implemented. A 600-cell here is an orientation pattern of five modules. The particle interpretation is open.

## Paired exposure

For each of four seeds (610–613), warm up 40 sweeps with four contacts per module. Use the same graph, local bases, orientations and update permutations across seven interventions. The 19 added contact layers each add one edge per module, up to all 23 neighbors. Separately, the allowed instantaneous turn directions shrink from six to one by retaining the first d vectors of an independently drawn fixed orthonormal basis at each module. This is a continuous local subspace restriction, a proxy for reduced admissible freedom. At level L, d = 6 - round(5L/19). Backtracking is identical and step guesses reset at the same times in every arm.

- Gradual. Two sweeps per level 1 through 18, 40 at 19, two per level 18 through 1.
- Abrupt. 18 sweeps baseline, 76 at 19 and 18 baseline.
- After the 112-sweep intervention, run 80 further baseline sweeps in every arm.

Both interventions have 1,444 extra neighbor-sweeps and 380 removed direction-sweeps per module when both factors are enabled. They differ in peak dwell and time since disconnection. Equal integrated exposure cannot isolate loading rate from release rate. The abrupt protocol is longer at peak than the gradual protocol. The peak midpoint below is sweep 56.

## Distributed neighborhood

At 34 checkpoints per arm, including the warmed state and the endpoint, screen all 42,504 five-module subsets by the largest departure of their ten pair minimum angles from 36 degrees. A candidate must clear 0.05 degrees and then match the full dot spectrum and geometric certification. Also check permutations of the 3+2 signature within 0.05 degrees. No matches at the 952 checkpoints. Short transients between samples remain possible. The closest five had worst error 3.28 degrees under the contact-only ramp. There is no preselected dense core in this experiment.

| Intervention | Shared 2T at midpoint /4 | Shared 2T at endpoint /4 |
|---|---:|---:|
| Baseline | 1 | 1 |
| Gradual contacts | 3 | 4 |
| Abrupt contacts | 1 | 2 |
| Gradual restriction only | 0 | 1 |
| Abrupt restriction only | 0 | 1 |
| Both gradual | 0 | 3 |
| Both abrupt | 0 | 2 |

Shared 2T means common 24-element unilateral quaternion rotations preserving every module, measured by intersecting stabilizers within 1e-4 chord error. It does not imply a 600-cell. All starts lacked this agreement; some develop it under baseline alone. The combined gradual case had mean active overlap 0.03302 at midpoint versus baseline 0.02558. At the endpoint the same base contacts averaged 0.02547 versus 0.02558. Combined abrupt averaged 0.03312 then 0.02552. These are exploratory paired means, with four starts only.

## Separate core experiment

Explicitly designate a five-module clique and put the other 19 on a degree-four ring. Each load level gives each core member one additional exterior neighbor, until all 95 cross edges are present. The exterior remains internally sparse. Each module's allowed rotation dimension follows its own additional degree. After release, the core becomes fully isolated again. Unlike the distributed experiment, no warmup. A flat comparison keeps the same clique separate for the whole run. This test imposes a preferred group size and a boundary. It cannot establish spontaneous selection of five modules.

For an exact initial 600-cell, baseline preserved 4/4. Every loaded trial lost the geometry at midpoint. Three of four gradual and one of four abrupt runs recovered after disconnection. The other four final states matched the 3+2 pair pattern. Recovery therefore differs from uninterrupted retention. For random initial core orientations the first four starts gave 2/4 baseline, 4/4 gradual and 1/4 abrupt. The four gradual matches began at sweeps 121–126, after the last external edge disappeared at 113. The abrupt success first matched before loading and recovered at 106 after disconnection at 95. Results apply to the designated five; the separate distributed scan above covers all subsets.

## Fresh random-core check

After inspecting the pilot, repeated the three random-core conditions for 12 new paired seeds, 620–631. Disconnected exterior updates are skipped only when they can no longer affect the core. Orientation states and module orders come from the same full 24-module draws. Matches require all 120 sorted dot-product rows within 1e-4 and endpoint verification against the Phase 4B geometry and multiplication table. The 3+2 column is a pair-angle signature only.

| Fresh starts | 600-cell at sweep 192 | 3+2 | Other |
|---|---:|---:|---:|
| No load | 5 | 7 | 0 |
| Gradual | 8 | 4 | 0 |
| Abrupt | 3 | 8 | 1 |

Neither loaded arm had a 600-cell at sweep 56. All eight gradual endpoint matches entered their final uninterrupted match interval on sweeps 121–124, after disconnection. All three abrupt matches did so at sweeps 108–109. Comparing gradual with baseline within seed gives five gains and two losses, and comparing gradual with abrupt gives six gains and one loss. All three abrupt successes also succeeded unloaded. The single unclassified abrupt endpoint (631) met the 3+2 criterion after 20 additional isolated sweeps with reset steps and a new order stream. Its primary classification stays unchanged.

**Reading.** No direct observation of formation at peak pressure. The strongest lead is that a gradual change of external contacts and available turns may favor later assembly during release in a predesignated clique. The original four and fresh twelve starts are small and exploratory. The positive result depends on a new, isolated five-clique protocol introduced for the survival control. The clique already self-assembles without external loading. The effect of narrowing versus adding contacts on that clique has not been separated. A decisive follow-up would keep some exterior connections on release, vary loading and unloading rates independently, and compare with matched peak dwell times. This does not derive exclusion, rigidity, consolidation, the number five or physical energy scales.

## Reproduction and data

Use the sibling Phase 4B and 4C packages with NumPy, NetworkX and threadpoolctl. From this folder run the following in order. These overwrite local generated arrays and CSVs. The simulation used single-thread MKL and OpenMP. PLAN.md predates the distributed runs. The core and fresh follow-ups are exploratory.

~~~powershell
python -B cycle.py
python -B measure.py
python -B control.py
python -B random_core.py
python -B checks.py
python -B fresh.py
python -B check_fresh.py
python -B extension.py
~~~

results.csv holds the 952 distributed records. Each numbered NPZ holds the graph layers, saved orientations and schedule log. control.csv and random.csv are per-sweep records for the exact and random designated clique tests. Core NPZs contain full snapshots at 56, 112, 192. fresh.csv records per-trial confirmation outcomes and fresh.npz contains the final core states. last_miss is the last sweep outside tolerance. extension631.npy is separate from all primary endpoints.
