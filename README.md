# SpectraLab 0.5 — local spectroscopy workbench

Development release for exploratory FTIR, Raman, UV-Vis and other one-dimensional spectra. It is not a chemical identification or clinical tool. No experimental spectra or identification library are bundled.

## Start
Open `SpectraLab_v0.5.html` in a modern browser, or run `python -m http.server 8000` in the source directory and open http://localhost:8000. No network needed for analysis, no account and no uploads. The external NIST link only opens when clicked. Local storage depends on browser origin and quotas; JSON backup is recommended.

## Workflow
1. Import one or more two-column numeric CSV, TSV or plain-text files (optional header; no quoted CSV, decimal commas or vendor binary formats). Coordinates are sorted descending; retain original instrument exports separately. Set modality, coordinate and intensity units, sample/replicate IDs, conditions, group and synthetic flag. Click Update metadata.
2. Apply processing to the selected spectrum. Original points remain intact; processing settings are saved per record. For batch processing, compatible sample metadata must match exactly; synthetic and non-synthetic records are kept separate. Batch is atomic if any processing call fails.
3. Find maxima, integrate bounded regions, export numeric CSV, analysis JSON and plot PNG. Original and processed plots have separate scales; positive local maxima are not necessarily absorption peaks in transmittance data.
4. Import references as records; mark role Reference, fill provenance (source, accession, license), modality, units and conditions. The software does not verify user-provided provenance or licenses. Confirm compatibility manually. Pearson correlation is descriptive, not chemical identity.
5. Select a comparable sample and run exploratory multivariate analysis (3–50 records; 3–2000 common-grid points). PCA scores, loadings, explained variance, coordinate grid, record identifiers, and k-means output are exportable. No hypothesis testing, independent-replicate inference, or concentration estimation.
6. Save locally or export project JSON. Reopen a v0.5 JSON project; raw points and applied settings are restored and processed values recomputed. v0.4 analysis JSON is not directly supported; reimport its original two-column points. Project export does not preserve transient plot/measurement selections; export separate analysis results.

## Methodology
* Quadratic Savitzky–Golay local regression, odd window 3–101 or 1 (off), uniform grid with one-sided edge polynomial fits. Linear interpolation only within measured range. No resolution enhancement.
* Endpoint baseline is a line through endpoint intensities; use only if endpoints represent background. AsLS minimizes weighted residual sum of squares plus lambda times the squared second differences of the baseline. Weights are p above and 1-p at/below baseline; solve by banded Cholesky, iterate until relative L2 weight change <= tolerance or iteration cap. Lambda is grid-dependent; upper bound 1e9. No automatic selection of optimal settings. Review nonconverged fits. Baseline is subtracted.
* Min-max normalization maps nonconstant intensities to [0,1]; constant spectra become zero. Normalized area has coordinate units times normalized intensity, not original physical units.
* Peak threshold is a fraction of observed range. Peak prominence uses surrounding minima before higher peaks, with plateau midpoint. Width is interpolated distance at half prominence (not generally FWHM). Signed trapezoidal integral interpolates endpoints; no extrapolation.
* Pearson r computed on equally spaced shared coordinates with >=80% sample coverage and at most 1000 points. No correction for instrument response or spectral misalignment.
* PCA centers each coordinate across spectra, without feature scaling. Symmetric sample Gram matrix is diagonalized by Jacobi rotations; negligible eigenvalues omitted (relative trace threshold 1e-12). Sign of PCs is arbitrary, degenerate components may rotate. K-means uses Euclidean distance, deterministic first-record/farthest-first initialization and Lloyd iterations, single start. Sensitive to order, scaling, outliers and k. No optimality guarantee.
* Reference and multivariate comparisons require the same nonempty modality/coordinate/intensity/conditions metadata, and explicit user confirmation. Synthetic label is user-maintained for imported spectra. Exploratory clustering never establishes material identity.

## Reproduce tests
Node 24: `node test.cjs`. Python 3.12: `pip install -r requirements-dev.txt`, then `python benchmark.py`. Browser: `playwright install chromium`, then `python browser_test.py` (set CHROMIUM_PATH if needed). Build standalone: `python build.py`. See VALIDATION_REPORT.md for actual run status.

## Sources
- SciPy: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.savgol_filter.html
- SciPy: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.peak_widths.html
- pybaselines: https://pybaselines.readthedocs.io/en/stable/generated/api/pybaselines.Baseline.asls.html
- scikit-learn: https://scikit-learn.org/stable/modules/generated/sklearn.decomposition.PCA.html
- scikit-learn: https://scikit-learn.org/stable/modules/generated/sklearn.cluster.KMeans.html
- NIST Chemistry WebBook: https://webbook.nist.gov/chemistry/

## Limits and roadmap
Real reference annotations, instrument-specific validation, uncertainty propagation, actual reference curation/license checks, vendor JCAMP-DX imports, multiple-start clustering, background workers, automated browser tests across Safari/Firefox, v0.4 project migration, and accessibility audit are future work. Limits: 50 records, 20,000 points each, 5 MB per input, 80 MB project imports. Processing is synchronous. Large projects may exceed localStorage quota: save JSON instead. This release is a development build pending browser and experimental validation.
