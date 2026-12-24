# Changelog

All notable changes to the **FRF Statistics** MATLAB library will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/), and this project adheres to Semantic Versioning.

## [1.2.0] - 2026-12-24

### Added
- **Linear PIR Synthesis Matrix (`FRF_SynthesisMatrix.m`):** Precomputes the exact real transformation matrix `W` (supporting SISO, 3D MIMO, and heterogeneous cell-array MIMO configurations) so repeated FRF-to-PIR conversions reduce to a single matrix-vector or matrix-matrix product matching `FRF_Supervector` to machine precision.
- **Cached $O(\log K)$ Sample Scoring (`FRF_ScoreFromCache.m`):** Scores single or batched FRF/PIR test observations (`alpha_min`, `z_max`, `out_of_bounds`, `pir_test`) directly against baseline statistics (`avg`, `sigma`, `band`, `chist`, `values`) already computed once by `FRF_PredictionBand`, eliminating repeated $O(B)$ bootstrapping during high-throughput screening or industrial process monitoring.
- **Optional PERMDISP Output in `FRF_permanova.m`:** Added an optional 5th output `p_disp` (computed only when `nargout >= 5`, with zero overhead or behavior change for existing 1–4 output callers) testing homogeneity of multivariate within-group dispersions (distances to group centroids) to distinguish mean shifts from variance heterogeneity.
- **Non-Fatal Guardrail Warnings:** Added suppressible non-fatal warnings in `FRF_pseudoimpulse.m` when `0 Hz` (DC) is included (`FRF_pseudoimpulse:ZeroFrequencyDC`) or when non-commensurate floating-point frequencies produce an unusually long time vector (`FRF_pseudoimpulse:LargeTimeVector`, `length(t) > 1e5`), with per-channel deduplication in `FRF_Supervector.m`.
- **Demonstration Script (`SCRIPT_CachedMonitoring_and_PERMDISP.m`):** Added a standalone showcase and benchmark script illustrating all `v1.2.0` features without external toolboxes.

---

## [1.1.0] - 2026-12-04

### Added
- **In-Repository Reference Manual Sources:** Imported `docs/Manual.tex` and `docs/references.bib` into the repository, added LaTeX/editor build-artifact rules to `.gitignore`, and rebuilt `Manual.pdf` synchronized with `v1.1.0`.

### Changed
- **`FRF_pseudoimpulse` Vector Orientation:** Aligned `FRF_pseudoimpulse.m` with the `L x 1` column-vector convention in both the conditional `ifft` fast path and the trigonometric fallback path, and updated callers (`FRF_Supervector.m`, `SCRIPT_Example.m`, `SCRIPT_MinBandExample.m`) accordingly.
- **Empirical Quantile & CDF Accuracy:**
  - `FRF_ConfidenceBand`, `FRF_ConfidenceBandDifference`, and `FRF_PredictionBand` now filter non-finite bootstrap statistics and compute `Cc` / `Cp` via exact linear interpolation of the sorted empirical distribution (`STAT`) rather than 1000-bin histogram edge lookup.
  - `FRF_MinimalPredictionBand` now filters non-finite `STAT` entries before sorting and computes `alpha` from the exact empirical CDF (`alpha = mean(STAT <= Cp)`) while retaining `chist` and `values` from `histcounts(..., 1000, 'Normalization', 'cdf')` for backward compatibility and plotting.
- **Performance Optimizations:** Added a conditional `O(N_fft log N_fft)` symmetric `ifft` fast path in `FRF_pseudoimpulse` and a precomputed squared Euclidean distance matrix (`D_sq`) path in `FRF_permanova` for high-dimensional (`L > N`, `N <= 2000`) datasets.
- **Help Headers, Manual & `README.md` Coherence:** Expanded `FRF_pseudoimpulse` help documentation, aligned MIMO (3D matrix and cell-array) and `values` (histogram bin-edge) descriptions across all core function headers and `docs/Manual.tex`, fixed broken Markdown code fences and example descriptions in `README.md`, and stripped a stray UTF-8 BOM and comment/LaTeX artifacts in example scripts.

### Fixed
- **Confidence Band `Cp` Typo & Zero-Variance Safeguards:** Fixed the `Cp` variable typo in `FRF_ConfidenceBand` and `FRF_ConfidenceBandDifference` (`band = [avg - Cc*sigma; avg + Cc*sigma]`), added `sb(sb == 0) = 1` guards in bootstrap loops, and ensured `FRF_MinimalPredictionBand` falls back cleanly on zero-variance features where `xt ~= xm` without inflating zero-variance points where `xt == xm`.
- **Heterogeneous MIMO Cell-Array Sample Counts:** `FRF_ConfidenceBand`, `FRF_PredictionBand`, and `FRF_ConfidenceBandDifference` now determine sample counts (`N`, `N1`, `N2`) cleanly for both matrix and 1 x M cell-array MIMO inputs.
- **Strict Validation & Orientation Normalization in `FRF_Plotbands`:** Enforced 1D numeric vector checks on `time` and `avg`, `2 x L` shape checking on `band`, and finite `1 x 3` RGB `[0, 1]` validation on `color`, while normalizing `time` and `avg` to row orientation internally so row (`1 x L`) and column (`L x 1`) inputs plot identically.

---

## [1.0.0] - 2026-09-14

### Added
- **Input Validation:** Added dimension checking to `FRF_Plotbands.m` to ensure the `time` and `avg` vectors are the exact same length, preventing cryptic MATLAB indexing errors.
- **Didactic Headers:** Completely rewrote the internal MATLAB help blocks (the comments under the `function` declarations) for all core functions. Typing `help FRF_Supervector` (or any other function) now provides detailed, formatted documentation on tensor dimensions, inputs, and outputs.
- **Out-of-Bounds Extraction:** Added a code snippet and methodology in the Reference Manual demonstrating how to dynamically extract and plot boundary violations using logical indexing.
- **Industrial Application Examples:** Expanded the Reference Manual to include a new subsection detailing Process Control and MIMO anomaly detection, bridging the gap between clinical neurology and chemical/industrial engineering.
- **Parameter Tuning Guidance:** Added formal recommendations in the manual for tuning the `alpha` parameter specifically for predictive maintenance and early-warning alarm sensitivity.

### Changed
- **Band Matrix Standardization:** Standardized the `band` output matrix order across `FRF_PredictionBand`, `FRF_ConfidenceBand`, `FRF_ConfidenceBandDifference`, and `FRF_MinimalPredictionBand`. 
  - *Row 1* is now strictly the lower bound (floor).
  - *Row 2* is now strictly the upper bound (ceiling).
- **Vector Orientation:** Forced all time-series outputs (such as `t` and `x` in `FRF_pseudoimpulse` and `FRF_Supervector`) to consistently output as column vectors ($L \times 1$). This prevents implicit expansion crashes during logical comparisons.
- **Manual Clarifications:** - Added a dedicated warning regarding 0 Hz (DC component) offsets. The library preserves the user's data structure but strongly recommends manual filtering of the DC component to prevent artificial static offsets in time-domain Pseudo Impulse Responses (PIRs).
  - Clarified the `values` output array in prediction band functions. Explicitly debunked the misconception that it holds the raw PIRs for every run, and advised users to utilize the tilde (`~`) operator to keep workspaces clean and save RAM.

### Fixed
- Fixed potential dimensional mismatch issues in `FRF_Plotbands` by enforcing strict validation prior to plotting.

---

### Links
* **GitHub Repository:** [https://github.com/VittorioFreiburg/FRF-statistics](https://github.com/VittorioFreiburg/FRF-statistics)
* **Software Archive (Zenodo Concept DOI):** [https://doi.org/10.5281/zenodo.22747031](https://doi.org/10.5281/zenodo.22747031)
* **Reference Manual (Zenodo Concept DOI):** [https://doi.org/10.5281/zenodo.18888166](https://doi.org/10.5281/zenodo.18888166)