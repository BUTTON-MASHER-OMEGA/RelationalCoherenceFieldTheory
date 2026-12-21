# Phase 4K | Relational flybys

**Contact duration mattered most early.** One sweep left a smaller orientation change than 96 in all eight matched starts without memory, and in all eight with memory removed at separation. The median residual shift had nearly plateaued by eight sweeps. Longer contact still made a difference to the precision of agreement between the two sides.

![Residual orientation](flyby.png)

## What survived separation

Each entry is the median shift after 64 disconnected sweeps. A and B receive equal weight. Units are fractions of the original distance between the two right symmetry sets. The value is neither a percentage of internal damage nor a deflection angle. A is six rigid 24-cell modules and B is twelve. Both sides have four internal links per module.

| Twelve-link contact sweeps | No memory | Memory only during encounter | Memory throughout | No-memory cases still sharing all 24 rotations across sides |
|---|---:|---:|---:|---:|
| 1 | .1398 | .1060 | <.000001 | 0/8 |
| 8 | .5059 | .2893 | <.000001 | 0/8 |
| 16 | .5053 | .2963 | <.000001 | 7/8 |
| 32 | .5053 | .2947 | <.000001 | 7/8 |
| 96 | .5053 | .2947 | <.000001 | 7/8 |

At eight sweeps the median separation after recovery without anchors was only .0021, despite no pair clearing the strict shared-set test. Seven cases passed by 16. The threshold crossing should not be interpreted as a sudden transition. The unanchored smaller side moved farther in 6/8 one-sweep cases and 8/8 at each longer full-width duration. Each of its modules had twice the external degree of a module on B, confounding population with direct exposure.

Both sides recovered internal agreement on all 24 right multipliers in every recovery branch. This does not require a return to the old orientation or relative arrangement. In seed 1405, side B, the unanchored closest-angle pattern differed by 11.58 degrees RMS from the isolated twin after 96 contact sweeps and 11.61 degrees after half-width contact. The median for the 96-sweep case across individual sides was only .147 degrees. No branch changed its mean shift by more than .001 between recovery sweeps 56 and 64. Longer stability remains open.

## Same count, different timing

| Schedule | Link-sweeps | No memory | Memory removed at split |
|---|---:|---:|---:|
| 8 full | 96 | .5059 | .2893 |
| 16 half | 96 | .5042 | .2051 |
| Rise and fall | 96 | .4904 | .0664 |
| Rise twice | 96 | .4857 | .1432 |

Rise and fall versus rise twice is the most controlled comparison. In both, each individual link is active equally often, step orders are identical and the entire first half matches exactly. The second half reverses the order of activation widths. With memory during contact, tapering gave a smaller residual in 7/8 starts, median paired reduction .0461. Without memory the median paired difference was only .0014 and the sign varied. This comparison was exploratory. It changes both the order of exposure and the width of the final contact.

Retained static anchors directly reward the initial directions. Recovery under those anchors is a positive control for restoring bias. The off branch inherits the identical state at separation and tests what remains without that reward.

## Mismatch and adjustment

At full width without anchors, median cumulative gross increases rose from .00477 after one sweep to .02462 after eight and .04256 after 96. Median signed changes were −.00199, −.00564 and −.00623. At 96 sweeps with memory these figures were .01489 gross and −.00317 signed. All active schedules had negative median signed changes. This is evidence of simultaneous worsening and relief across contacts. The model does not establish sustained net generation. Median accepted path per module at 96 sweeps was .696 on A and .618 on B without memory, versus .268 and .213 with memory. Optimizer motion is not physical work.

The trajectory in this test is a symmetry orientation. Contact duration and changing graph links give a controlled interaction window. There is no velocity, trajectory through space, gravity, or conservation law for momentum. The eight paired seeds are reused across conditions. The 144 saved contact records and 216 recovery branches include shared prefixes and controls.

[Plan](PLAN.md) · [Methods](METHODS.md) · [Contact results](encounters.csv) · [Recovery](recovery.csv) · [Internal angles](internal.csv)
