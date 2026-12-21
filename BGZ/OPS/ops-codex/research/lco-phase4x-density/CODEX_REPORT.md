# Phase 4X | Contact density and recovery

The regular 600-cell deformed least at release in all 224 matched comparisons. The advantage was temporary. No tested positive contact count reliably protected the shape after unrestricted release. A separate intervention that discarded directions outside a four-dimensional span dramatically altered recovery.

![600-cell release trajectories](release.png)

## Design

Use the eight 4W entry settings from one 4V host (seed 47047). Reuse the guest orientation, phases, shuffled identities and balanced port assignments. Five treatments share each setting. R is the regular 600-cell, T the 3+2, X the 2+2+1, U five independently rotated 24-cells, and H five cells sharing right symmetry. R, T, X have established composite shapes under the earlier rigid rule. All 120 points move freely here. T, X, U and H change even in isolation. Consequently raw retention includes their own relaxation.

Compare six positive bridge counts and a second placement of five bridges, four durations and eight settings. The resulting 224 comparisons per shape are related, not independent replicates. Every guest point has 119 internal contacts and at most one positive reciprocal external link. Host load increases with bridge count. The clustered five use one module and the same host targets as the distributed five. Except for that treatment bridge sets are nested. All guests retain a complete internal graph after removal. No new noise or drives are added. Time is a solver index.

## Results

Median RMS change of the full labeled Gram matrix after 32 units of contact, followed by unrestricted release.

| External links | R at release | T | X | U | H | R after 128 more | R after 512 more |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | .092 | .088 | .145 | .133 | 0 | 0 |
| 1 | .00022 | .092 | .088 | .145 | .133 | .215 | .391 |
| 5 spread | .00496 | .092 | .089 | .145 | .133 | .336 | .398 |
| 5 clustered | .00663 | .092 | .089 | .145 | .133 | .337 | .395 |
| 10 | .00778 | .093 | .091 | .145 | .134 | .339 | .425 |
| 25 | .02216 | .098 | .098 | .146 | .136 | .341 | .433 |
| 60 | .03968 | .106 | .106 | .151 | .143 | .343 | .432 |
| 120 | .05904 | .114 | .112 | .156 | .146 | .345 | .432 |

R was closest to entry in 224/224 comparisons at release and 128 units later, then 210/224 at 512. Even the smallest R error at 512 was .339. Across all 1120 positive exposures, no final shape met even the loose .01 RMS tolerance. Of 1072 that departed by the strict maximum error threshold .0001 at release, 15 briefly reentered tolerance at a sampled time but none stayed there through 512. No registered constituent passed the 24-cell sorted-row test at 512. Alternative groupings were not searched.

Duration and time to evolve must be separated. At fixed elapsed time 160, the median R error for 25 contacts ranged only .335 to .341 across the four durations. With a one-unit pulse, all 56 R cases were within .01 RMS at disconnection, yet all subsequently departed. Sparse contact can delay a change. The early rate and eventual extent need not be monotone in contact count.

## Exploratory span controls

1. Restrict R to its original four-dimensional span throughout, projecting guest updates into it while allowing the host to respond. Of 224 positive exposures, 164 failed strict tolerance at removal and 60 remained within tolerance. All 224 matched the starting labeled Gram matrix by 512 after removal. This changes how the guest responds during contact.
2. Let R evolve unrestricted through the encounter. At release, keep only the four leading singular directions of the guest, normalize each point and then relax in that span. The selection uses no reference coordinates. Projection alone gave 48/224 matches. By 512 there were 174/224, including all 168 shorter encounters. Continuing the 56 longest encounters to 4096 gave 54/56 matches at both post-release steps 1 and .5. Combining the shorter results at 512 with the longer check gives 222/224 at different horizons. Both labeled misses involved one link. One had a matching sorted dot signature, consistent with a relabeling but not a congruence certificate.
3. Projecting onto the original span at release instead gave 176/224 at 512.

These interventions deliberately remove degrees of freedom. They show that the remaining state often contains enough structure for recovery under a restricted rule. They do not establish natural rank selection or a physical projection. The 4S transverse instability provides a plausible explanation for growth after removal.

## Numerical checks and limitations

NVIDIA GeForce RTX 4060 Laptop GPU, PyTorch float64, normalized midpoint at step 1. All 40 matched 25-link time-32 states agreed with 4W CPU calculations within 1e-10. At release a relative singular-value cutoff of 1e-12 discards numerical remnants and zero columns remain zero. Initial Gram change from this operation was below 1.4e-14. The simulated zero-contact branch in a 24-component basis developed spurious directions at long durations from roundoff, so all reported no-contact baselines use the exact 4-component support from the outset. The raw zero-contact branch in main files is retained for audit only.

The first setting repeated at half steps and at relative cutoff 1e-8 still gave zero loose final matches. At a much stronger cutoff of 1e-5 two of 140 contacted trials stayed close at the final sample. Very weak contacts are sensitive to discarding small components. For a one-unit one-link pulse the final R participation in the first setting changed from about six to five to four as the cutoff increased. Avoid claiming a universal zero threshold, exact final rank or irreversible loss from this test. The host size and embedding were held fixed for comparability.

## Reproduction

From this folder run Python with -B on pulse.py, twins.py, metrics.py, verify_density.py, plane.py, post.py, longer.py and chart.py in that order. Keep sibling 4W, 4V and 4N folders available. trials.csv contains all primary samples, including isolated comparisons. Use half.csv, strict.csv and trim.csv for numerical controls. plane.npz, best.npz, original.npz and long1.npz contain the intervention checks. PLAN.md predates outcomes. The early projection comparisons and longer replay were follow-ups.
