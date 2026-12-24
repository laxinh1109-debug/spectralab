# SpectraLab 0.5 validation report — 2026-12-23

## Baseline audit
Input: SpectraLab_v0.4_Source.zip, SHA-256 30616d6c11dc72f88eb2e4073f7f759eb7e6a3c36a077718ce24856d9f3d5b00. Read all six files; ran the 25 existing assertions successfully before modification.
| Severity | Finding | Status |
|---|---|---|
| High | Fixed coordinate unit, no intensity metadata | Implemented user units, modality, conditions |
| High | Fixed ALS p/iterations, no convergence report | Implemented configurable parameters, report |
| High | No project restore, single spectrum only | Implemented v0.5 project JSON, multi-record storage; v0.4 migration pending |
| High | No real experimental validation or verified reference library | Not resolved; user-provided reference provenance only |
| Medium | Delimiter collapse could mask empty cells | Fixed and tested |
| Medium | No replicate metadata, batch or multivariate tools | Implemented; no inferential statistics |
| Medium | Stale results and hard-coded plot labels | Updated derived-state invalidation and dynamic labels |
| Medium | No independent multi-algorithm benchmark | Added and ran synthetic benchmark |
| Medium | Browser test coverage limited | Extended suite; current environment cannot launch Chromium |
| Low | README version mismatch and no repeatable standalone build | Corrected, build.py included |

## Actual tests
Node v24.24.0: 25 prior + 18 new assertions passed (43 total). JavaScript syntax check passed.
Independent comparison used deterministic synthetic arrays, NumPy 2.3.5, SciPy 1.17.0 and scikit-learn 1.8.0. No external lab data. Full stdout in benchmark-results.txt.
- SG: 9 comparisons, maximum absolute error 1.91e-14.
- Peak prominence: 269 synthetic maxima, maximum absolute error 0; half-prominence width error 1.14e-13 coordinate units.
- ALS: 3 curves with n=301,501,701 and lambda=1e3,1e5,1e7; p=.01,.03,.1. All converged (9,6,4 iterations). Max absolute corrected-intensity discrepancy 1.71e-9. Reference independently constructed using scipy.sparse and spsolve.
- PCA: 12 x 80 synthetic matrix, sklearn full SVD; variance maximum absolute discrepancy 1.4211e-13, scores and loadings agree within specified tolerances after sign alignment. No degenerate-eigenspace comparison performed.
- K-means: same deterministic initialization supplied to sklearn Lloyd implementation; identical labels, inertia absolute difference 8.88e-16 on one fixture. Not a general clustering accuracy claim.
- Signed integration matched SciPy trapezoid on irregular coordinates with interpolated boundaries.
- 20,000 points, SG window 11 and ALS: 474 ms in Node, 8 iterations. Single-run timing only, not browser performance.
- Chromium: attempted Playwright launch; failed before navigation because /usr/lib/chromium/chromium does not exist. Thus no UI E2E, reload, persistence, mobile, or download checks marked passed. The test can be rerun on Mac or another machine with browser installed. Safari/Firefox not run.

## Interpretation and next validation
The comparisons establish numerical agreement on the specified fixtures, not spectroscopy accuracy, polymer identity, measurement precision or reliability on unknown real spectra. Collect known-reference instrument exports and acquisition metadata, preserve originals, compare against trusted instrument software, document preprocessing effects and repeatability, and evaluate performance on independent reference specimens. Do not use synthetic results as experimental evidence.

## Deployment review — 2026-12-24
Re-ran the 43 original assertions and five edge-case additions (all passed) and the independent synthetic benchmark (passed). See updated stdout files. The extra tests verify Pearson scale invariance at extreme magnitudes, metadata compatibility safeguards, and empty project validity. Local Chromium launch still fails because the installed launcher references a missing executable; do not treat the browser suite as passed. Real-instrument and reference-specimen validation remains outstanding.
