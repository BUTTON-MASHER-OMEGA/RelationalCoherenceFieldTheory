# Phase 4I methods and data guide

## Experiment

Five groups of five rigid 24-cell modules give 600 quaternion points, with no spatial centers. R is a regular 600-cell start, T is 3+2, N is independently randomized. Use Phase 4B endpoints from batch2081 and the Phase 4E update. Sample templates with replacement, randomly permute each group, set its handedness sign by quaternion conjugation and apply independent common left and right unit quaternion rotations. Within each seed these draws and update orders are matched across assignments. Mixed runs use a random two-R three-T assignment and its complement, so each slot gets both starts. The seed, not a contact or a group, is the natural independent unit. Eight seeds give exploratory counts only.

Each graph has 25 modules and 100 undirected links. Linked retains five complete groups plus five random matched links for every group pair. Free is a random eight-regular graph independent of labels. Both have fixed links. In the random-start control the group labels are just partitions. Each sweep visits every module once in shuffled order. The local optimizer proposes six-generator rotations and accepts a decrease in its own mean plus variance over contact slots with the inherited padding. There is no label-dependent attraction, module exchange move or neighbor veto. Internal links are part of scoring. The mismatch tables consider only links between original groups.

The separate release branch at sweep 128 restores only the five original cliques, resets step sizes and runs for 96 sweeps. This probes which basin each selected group reaches when isolated. The random-start controls stop before release.

## Detectors

Every exposure sweep including the starting snapshot is scanned for all five-module subsets, using necessary pair filters before testing. A regular 600-cell requires the sorted Gram rows to match the reference within 0.0001. The 3+2 detector requires the full ten-angle incidence pattern within 0.05 degrees. Both are strict and can miss distorted relatives. A contact need not exist between the members. Scans are insensitive to group labels.

For each hand a module has 24 quaternion multipliers that preserve its point set. Identity and the antipodal map are automatic. Search for maximal cliques of mutually matching nontrivial multipliers from at least three modules spanning at least two starting groups. Quaternions must agree within chord distance 0.0001, with a secondary 0.01 screen. A recorded episode follows the same membership and hand on consecutive snapshots, allowing the particular shared rotation to change. Maximal cliques can disappear by joining larger groups. The duration of a subgroup within a larger one may be longer. This detector covers one family of collective organization only.

The stronger full-alignment check matches all 24 elements one-to-one against module zero and checks every pair of corresponding elements in the same hand. Duration counts consecutive snapshots ending at sweep 128. These episodes are right-censored. Identical sets of permitted rotations do not require identical orientations, a new rigid object or connected motion.

Post hoc tests include random starts, the full-alignment persistence check, a perturbation branch and two contact extensions. In mixed runs ending fully aligned, apply a 0.08 tangent step in a random direction to one randomly chosen module. Compare with the unperturbed endpoint using identical new orders and initial step sizes 0.1 for 32 sweeps. Record the first sweep after which full agreement in the original hand persists to the end. Zero means absent at 32. The actual multipliers can drift. This branch retains the exposure graph.

## Data

- neighborhoods.csv gives final common multiplier counts in both hands. Span concerns at least one nontrivial shared rotation. alignment.csv uses the stronger 24-element criterion.
- groups.csv reports original shape, shape under load, release class, RMS drift of the ten sorted closest angles in degrees and accumulated mean accepted path per module.
- events.csv gives signature, zero-based module IDs and inclusive sweep intervals. R and T by themselves denote shape detections. L or R followed by a tolerance denotes shared rotations.
- contacts.csv uses z = exp(8(dot − 1)) per vertex pair. Load is the mean over 576 slots per link and over post-sweep snapshots in the window. Up and down sum positive and negative magnitudes separately after each endpoint move, averaged per slot per sweep. Net equals up minus down. Each sweep is checked against the actual link change to 1e−12. Windows are 1–16, 17–112 and 113–128. Scores ending in _z center on the median and divide by 1.4826 times median absolute deviation within graph and window, with random controls separate. Above three flags an outlier for inspection. Scores can be very large when nearly every link has settled. They are not significance tests.
- extended.csv continues the highest late up link per graph among structured starts, selected retrospectively. Continue the entire neighborhood with new random orders and reset steps, logging only that link. This tests sensitivity to further relaxation, not an uninterrupted lifetime.
- Raw NPZ files contain every orientation via the first four orthonormal vertices, contacts, exposure fluxes, loads and accepted path lengths. Reconstruct the points as m.H @ frames. The JSON .log files cache scans.

## Reproduce

In a fresh copy of this folder without cached outputs run Python with -B on simulate.py, watch.py, control.py, summarize.py, perturb.py, details.py and extend.py in order. Requires the sibling 4B batch, Phase 4E model, NumPy, SciPy, NetworkX, pandas and Matplotlib. The watcher and perturbation scripts can also run while data are generated. Regenerate caches when changing simulations.

Run exceptions.py to extend only unclassified original quintets by another 256 isolated sweeps. Run regroup.py for the post hoc one-per-slot random draw, fixed by seed, using the 128-sweep snapshot, fresh order and step size 0.1 for 96 sweeps. Neither follow-up alters the original classifications.
