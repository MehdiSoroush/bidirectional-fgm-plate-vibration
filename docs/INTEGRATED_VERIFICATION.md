# Integrated numerical verification and reproducibility

## Qualification scope

The published baseline is commit `3c6cd8ca833ac23fc80f51c215586efd34624c06`. Pull requests #1–#4 were integrated by exact Git file blobs into `1228e78378bcec5dab78fd975989c8e39a3cfdec`; all 32 changed paths were disjoint. The regeneration candidate was `8b044855b50b9822a2a556b9eae03567bb2d4624`, tree `03474e6a68ee0bc029686783688471acb2fcf635`. The [branch CI](https://github.com/MehdiSoroush/bidirectional-fgm-plate-vibration/actions/runs/47803737571), [pull-request CI](https://github.com/MehdiSoroush/bidirectional-fgm-plate-vibration/actions/runs/47803750696) and [full regeneration](https://github.com/MehdiSoroush/bidirectional-fgm-plate-vibration/actions/runs/47803750897) succeeded. The latter checked out PR merge commit `3002a7dc18d76b0811ebe6376e35c3b756e9ca3c` with the identical candidate tree and executed 168 regression tests.

## Reproducibility procedure

The original published output tables were compared with an original-solver control and the integrated solver regenerated in the same environment (Python 3.12.16, NumPy 2.5.5, SciPy 1.18.1, Matplotlib 3.11.2; single-thread numerical-library settings). The dependency versions are recorded in `requirements-reproducibility.txt`. All 11 recorded source files, including five Abaqus nodal exports and six reference tables, retained their SHA-256 hashes. The generated spatial coefficient table was treated separately. The symmetric numerical criterion was `abs(a-b) <= 1e-12 + 1e-8*max(abs(a),abs(b))`. The two existing generated tables (five Ritz frequencies and six spatial nonlinear cases) exhibited zero numerical review flags. Control and integrated table values were identical.

The regenerated inventory includes 25 files under results/ (five CSVs and ten figures in PNG and SVG), plus the spatial coefficient table. Relative to the published results directory, 11 files are new, one is a compared CSV, and 13 are changed figures. All 20 generated figure files were rendered for visual inspection; five PNGs were byte-identical to the same-environment original-solver control. The intentional changes include the five-case modal residual comparison, consistent sign-normalized modal fields, clarified thickness caption and DOP853 response plot. The regenerated figures display the same benchmark trends; historical figures remain available in the original commit.

The archived qualification manifest (artifact 16053300469) has SHA-256 `57b8adf7af2b1f19ec03b93b9aaf9f90d5816bc65f3571511f9e2dcf92e52729`. Each output was checked against this manifest. The [staging workflow](https://github.com/MehdiSoroush/bidirectional-fgm-plate-vibration/actions/runs/47804301043) verified the pinned artifact and all eleven immutable data hashes before committing precisely 26 outputs at `992d75273b006b0891953de8813429c262126011`. Git blob hashes were independently computed from the downloaded archive and verified before integration. The staging workflow is excluded from the integration tree.

## Recorded linear modal comparisons

All five meshes are complete, planar and have zero normalized edge U3, comprising 18,165 nodal values. Enriched Ritz MAC ranges from 0.99996293 to 0.99998717; relative best-fit residual ranges from 0.3583% to 0.6088%. The recorded Abaqus frequency differences relative to Ritz range from -2.824% to -3.420%. These values compare recorded linear displacement fields and frequencies, not new licensed solver results.

## Reconstructed nonlinear response

The three dimensional cubic-oscillator histories each contain 6001 samples over 30 ms, with the first 8 ms plotted. DOP853 uses relative and absolute tolerances of 1e-10 and 1e-12; repeat integration with 1e-12 and 1e-13 verifies the histories.

| Gradation | Sampled peak displacement (m) | Peak/thickness | Maximum repeat displacement difference (m) |
| --- | ---: | ---: | ---: |
| (0,0) | 0.110721560 | 2.76804 | 2.1134e-10 |
| (1,0) | 0.125201153 | 3.13003 | 1.4746e-10 |
| (1,1) | 0.149170339 | 3.72926 | 1.7029e-9 |

The maximum velocity differences were 2.972e-6, 2.060e-6 and 2.482e-5 m/s, respectively. These numerical checks do not establish physical accuracy of the assumed single-mode reduction at amplitudes several times the thickness. The mapping of the historical forcing amplitude to distributed pressure remains unresolved. Native Mathematica histories were not recovered or re-executed.

The conservative oscillator frequency ratio at 20 mm is 1.1156876847. For the (1,1) spatial case, increasing the in-plane terms per direction from one to eight reduces Q from 7.359684257e9 to 5.456737605e9 m^-2 s^-2 (25.86%). The relaxed membrane energy is monotonically nonincreasing over this sequence. The final value matches the six-case spatial table; convergence for arbitrary gradations and amplitudes is not established.

## Strict repeat regeneration

The [repeat workflow](https://github.com/MehdiSoroush/bidirectional-fgm-plate-vibration/actions/runs/47804782903) on candidate `616dd33e4b9e0d5bc569c6a482b2699f7a201f86` passed 168 tests and reproduced all 26 tracked outputs: 22 byte-identical and four within the declared numerical criteria, with no numerical or graphical review flags.

## Repeat sensitivity and scoped comparison rules

The [subsequent repeat](https://github.com/MehdiSoroush/bidirectional-fgm-plate-vibration/actions/runs/47805585490) passed all 168 tests but flagged the transient CSV and spatial-gradation SVG. The largest displacement and velocity changes were 2.0344e-11 m and 2.5583e-7 m/s, respectively. All 50 flagged comparisons concerned near-zero trajectory samples; both integrations passed the independent tighter-tolerance integration check. The SVG differed only in two axis path coordinates by 1e-6 point; its corresponding PNG was byte-identical.

The general numeric criterion is unchanged. For the six displacement/velocity columns of the transient CSV alone, absolute floors of 1e-10 m and 1e-6 m/s are used with the same relative tolerance. These floors are well below the independent tighter-integration comparison bounds. SVG roundoff requires identical XML structure and attributes except path coordinate changes no larger than 2e-6 point, plus a byte-identical corresponding PNG. Structural, text, styling or larger coordinate changes remain review flags. Two additional regression tests exercise acceptance and rejection of these rules. No governing equations or qualified output files were altered.

The [scoped repeat qualification](https://github.com/MehdiSoroush/bidirectional-fgm-plate-vibration/actions/runs/47806519156) passed 170 tests and qualified all 26 outputs: 20 byte-identical, five within numerical criteria and one SVG coordinate-roundoff classification with an identical PNG counterpart. Both branch and pull-request platform checks passed.

## Synchronized technical research report

The expanded December 2026 report was typeset from the tracked Markdown, ten qualified scientific plots and seven original-report figures extracted from the archived October PDF (Git blob b2f1088ef1dca89535b971140dd941c0c1eb2537). The [final report build](https://github.com/MehdiSoroush/bidirectional-fgm-plate-vibration/actions/runs/47807199252) used pinned source commit `57e9162c83568afb9ad385f458afcf7dded8d73d`, tree `a5eced10e1947c2d96703f0df351b1fef61e53ea`. Its preflight verified benchmark text, 16 pages and all 17 image bounds, with no missing-character warnings. The PDF and historical images were retrieved from artifact 16055100012, rendered for visual inspection and checked by hash before integration. The report SHA-256 is `cec11b1644660af1d698f718b90a608c384c626a2842126e5c00ef07e793d990`; Git blob `8584979c6844303b3fb658a05ce2e29b8e6f1fb1`. The seven extracted images are tracked so the Markdown renders independently. The archival PDF remains unchanged. The isolated build workflow is excluded from the integration tree.

## Remaining scientific scope

The original Airy-stress derivation and forcing definition require independent notebook verification. The recorded Abaqus cases concern linear free vibration. The nonlinear spatial reduction requires matched-restraint nonlinear finite-element comparison, further basis and amplitude studies, and investigation of movable or mixed in-plane supports. The idealized constitutive law is not experimentally calibrated.
