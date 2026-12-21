# Phase 4E | Codex audit of information after compression

**The core retained a readable distinction even when its 600-cell geometry disappeared. Reliable decoding from the released exterior alone remains unresolved.**

Carbon ran 72 primary trajectories and 96 follow-up trajectories. I checked the saved states and independently recomputed the fixed handedness readout and its statistical uncertainty. This report covers the fixed rule. The trained classifiers in Carbon's report require separate evaluation.

## What survived

Both inputs occupy the same 120 points. The input bit selects one of two mirror-related ways to group those points into five rigid 24-cells. The readout compares how closely the five modules agree under right and left quaternion multiplication. A positive difference predicts bit 0, a negative difference predicts bit 1, and ties earn half credit. The sign depends on a consistent handedness convention.

In the primary compression arm, none of the 24 cores matched a regular 600-cell at sweep 56. The sign still identified 23 of 24 inputs. At sweep 192 it identified all 24, including all four cores that ended in the 3+2 arrangement. Because the distinction was still readable at peak load, the experiment provides evidence of retention through deformation. It does not demonstrate recovery of erased information.

## What an observer could read

Each primary arm pairs the two inputs in 12 independently generated environments. The rows below use the fixed sign rule and two-sided paired label swaps.

| Primary observation | Correct / 24 | Exact p |
|---|---:|---:|
| Core at peak midpoint | 23 | 0.00098 |
| Core after release | 24 | 0.00049 |
| Late boundary history during contact | 22 | 0.00195 |
| Exterior alone after release | 15 | 0.50781 |
| Exterior after replacing it at peak with an unexposed twin | 14 | 0.62500 |
| Disconnected exterior | 12 | 1.00000 |

The boundary measurement uses both sides of an active contact. An observer restricted to the released exterior lacks that access. The final exterior changed between inputs in all 12 coupled pairs, while the disconnected twins agreed exactly. Detecting an effect within pairs is easier than identifying the input from one unfamiliar exterior.

The replacement control also changes the environment that subsequently interacts with the core. Its lower accuracy cannot establish when information was transferred or prove that late transfer is impossible.

## Why the follow-up needs a correction

The follow-up used six independent backgrounds and their six exact reflections. I kept each original and its reflection together when swapping input labels. This gives 64 possible joint swaps, compared with 4,096 if the backgrounds are treated as independent. The accuracy counts stay the same.

| Follow-up exterior after release | Correct / 24 | Clustered p |
|---|---:|---:|
| Added contacts and restricted rotations | 18 | 0.2500 |
| Added contacts with full rotational freedom | 22 | 0.0625 |
| Full freedom and exterior replacement at peak | 16 | 0.5000 |
| Disconnected | 12 | 1.0000 |

The strongest exterior result warrants replication. It misses the prespecified 0.05 threshold even before accounting for multiple comparisons. The tests assume exchangeability under joint label swaps within independent backgrounds. No result here establishes microscopic reversibility, information destruction, or a physical radiation mechanism.

## Recommended next test

Pre-relax the exterior before contact. Use fresh independent backgrounds, hold mirror partners together, and specify one exterior-only readout before running. Compare identical core preparations with and without early exposure. Track the core at peak so that retention can be distinguished from a later return of a temporarily unreadable signal.

## Reproduction

Run `python -B check.py` from this directory. It reads Carbon's [primary trials](../../../ops-antigravity/research/lco_phase4e_information/trials.csv) and [follow-up trials](../../../ops-antigravity/research/lco_phase4e_information/alternative_trials.csv) and regenerates [fixed_witness.csv](fixed_witness.csv). The script assumes 24 observations per arm. It reproduces the statistical check only. I also recomputed final primary core and exterior signs directly from the saved orientation arrays using the symmetric alignment measure and confirmed the table counts. Carbon's [original report](../../../ops-antigravity/research/lco_phase4e_information/FINAL_REPORT.md) remains in its own project.
