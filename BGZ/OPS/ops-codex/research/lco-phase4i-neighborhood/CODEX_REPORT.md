# Phase 4I | Five groups in a shared neighborhood

The most informative observation came before isolation. Some neighborhoods acquired the same 24 rotations across all 25 modules. That measurement predicted the regular 600-cell geometry after the contact graph was changed to independent five-module cliques. The alignment itself was visible in the neighborhood. The regular five-module geometry appeared only after the intervention.

## What persisted during exposure?

There were eight paired environments, two graphs, four structured assignments and one post hoc random control per graph and seed. All 320 original shapes fell outside the strict tolerances in the first sweep. No combination of five modules met either strict shape test during sweeps 1–128 in any of the 80 runs. Deformation alone is enough to fail these tests. Fixed links prevent testing spontaneous bond formation or breakup.

| Starting modules | Original internal links retained | Group labels ignored | Full alignment at sweep 128 |
|---|---:|---:|---:|
| Five regular groups | 5/8 | 4/8 | 9/16 |
| Five 3+2 groups | 6/8 | 5/8 | 11/16 |
| Mixed groups | 9/16 | 5/16 | 14/32 |
| Random modules | 3/8 | 3/8 | 6/16 |

A single rigid 24-cell already has 24 left and 24 right quaternion symmetries. At initialization only the identity and antipodal map were shared across the entire neighborhood. The measured event is agreement on all 24 multipliers in one hand across all 25 modules. The modules need not coincide. This test does not establish a bound composite.

Across all 40 aligned endpoints the final uninterrupted interval of full agreement lasted 52–111 sampled sweeps, still present at cutoff. In the 14 mixed cases it lasted 72–111. Perturbing one module in each of these 14 broke full agreement. All 14 restored the same hand within 8–15 sweeps (median 11) and retained it through sweep 32 of the branch. All unperturbed twins remained aligned. This does not require the exact original orientation to return.

The longest smaller maximal group sharing a nontrivial rotation at strict tolerance had three modules from different origins, IDs 10, 18 and 22 in seed 1204, free, regular. It lasted 33 snapshots (85–117). In a mixed run, seed 1202 free RTTTR, modules 0, 2, 11 and 19 shared a left rotation for 23 snapshots through cutoff. Maximal membership can change as a larger group forms.

## Isolation and regrouping

The next comparison was discovered after inspecting the data. At sweep 128 we disconnected the neighborhood and supplied the original groups as five independent complete graphs for 96 sweeps.

| Neighborhood state | Original start | Regular after release | 3+2 after release | Unclassified |
|---|---|---:|---:|---:|
| Full alignment | Regular | 80 | 0 | 0 |
| Full alignment | 3+2 | 90 | 0 | 0 |
| Less than full | Regular | 42 | 37 | 1 |
| Less than full | 3+2 | 33 | 35 | 2 |

All three exceptions passed the 3+2 test after a further 256 isolated sweeps. The earlier one-way recovery pattern from 4G does not generalize. Here regular starts also ended as 3+2. The group outcomes share environments and are not independent trials.

As a post hoc check we drew one module from each of the five original slots, keeping the draw fixed within seed. We isolated that quintet as a new clique in each of the 80 runs. All were unclassified at the time of selection. After 96 sweeps the result was regular in 40/40 fully aligned and 20/40 other neighborhoods. The remaining 20 were 3+2. All six fully aligned random controls also yielded regular quintets. Only one draw per neighborhood was tested. This is evidence for compatibility under a supplied grouping. It does not show spontaneous aggregation, necessity or a universal rule.

## Mismatch activity

![Mean gross increases across original group boundaries on a logarithmic scale](activity.png)

Within mixed runs, links between two 3+2 starts had the highest average early gross increase in five of eight seeds on each graph. The early per-slot means, pooling links, were as follows. Labels identify origins after deformation.

| Graph | Regular–regular | Regular–3+2 | 3+2–3+2 |
|---|---:|---:|---:|
| Linked | .003703 | .004052 | .004220 |
| Free | .004444 | .004445 | .004551 |

Net change was negative in all six averages. There was no consistent exceptional source. Large gross changes can arise from a moving module making some contacts worse while others improve. The median late gross increase was very small, so the relative outlier rule flagged many active links (302/1600 linked and 776/2680 free) and should not be read as a rare-event probability. Only one late mean load exceeded its threshold among structured runs.

- Seed 1206, linked, all regular, modules 1 and 18. This was the single high-load flag (.035924) and the busiest late link on this graph. Mean increases per sweep were .001778 and decreases .001726. On extension, activity fell and rose again before dropping to 0.000000058 in the final 16 sweeps. Mean load remained .03455 over the final 64 sweeps. A high static load can outlast the motion.
- Seed 1201, free, TRTTR, modules 14 and 19 from two 3+2 starts. Mean increases .002131 and decreases .002159. Final 16-sweep increases fell to .0000416. Both extended neighborhoods had full alignment at sweep 384. The alignment table uses sweep 128 only.

## Interpretation

The strongest lead is that a shared symmetry can make a neighborhood ready to form a regular configuration on regrouping. The current update may preserve aligned symmetry by construction once reached. Test that mechanism independently, including the symmetry of the gradient, before interpreting it as physical memory. No projection, confinement, energy or sustained mismatch generation is established.

[Methods](METHODS.md) · [Initial plan](PLAN.md) · [Alignment](alignment.csv) · [Regrouping](regroup.csv) · [Contacts](contacts.csv) · [Extensions](extended.csv)
