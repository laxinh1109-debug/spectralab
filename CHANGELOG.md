# Changelog

## 0.5 — 2026-12-23
- Retained v0.4 core numerical algorithms and 25 original regression assertions.
- Added 18 assertions, independent SciPy/scikit-learn benchmark and Playwright workflow.
- Added configurable AsLS asymmetry, iteration cap, tolerance and convergence report.
- Added multi-record projects, units and modality metadata, sample and technical/independent replicate labels, groups, synthetic flags and reference provenance.
- Added atomic compatible batch application; JSON save/restore and browser localStorage backup.
- Added original and processed plots, PNG/CSV/JSON exports and visible warnings.
- Added reference records, metadata compatibility checks and exploratory PCA/k-means.
- Delimited missing-cell rejection and common-grid endpoint fix.
- Remaining: browser executable missing in current environment; real-data validation pending; reference provenance not independently verified; no v0.4 JSON migration.

## 0.5 — deployment review, 2026-12-24
- Scale Pearson inputs to avoid overflow/underflow with extreme but supported intensities.
- Reject unspecified modality and whitespace-only metadata in compatibility checks.
- Added five regression checks; rebuilt the standalone artifact without altering interface markup or styling.

## 0.5 — workbench redesign, 2026-12-24
- Move the spectrum plot above processing controls; separate analysis and export actions.
- Improve typography, contrast, spacing, desktop navigation and narrow-screen layout.
- Preserve all input/control IDs and numerical JavaScript. All 48 unit assertions pass.
