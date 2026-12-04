# Changelog

All notable changes to the **FRF Statistics** MATLAB library will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/), and this project adheres to Semantic Versioning.

## [Unreleased] - 2026-12-04

### Changed
- **`FRF_pseudoimpulse` Vector Orientation:** Aligned `FRF_pseudoimpulse.m` with the `L x 1` column-vector convention in both the conditional `ifft` fast path and the trigonometric fallback path, and updated callers (`FRF_Supervector.m`, `SCRIPT_Example.m`, `SCRIPT_MinBandExample.m`) accordingly.
- **Empirical Quantile & CDF Accuracy:**
  - `FRF_ConfidenceBand`, `FRF_ConfidenceBandDifference`, and `FRF_PredictionBand` now filter non-finite bootstrap statistics and compute `Cc` / `Cp` via exact linear interpolation of the sorted empirical distribution (`STAT`) rather than 1000-bin histogram edge lookup.
  - `FRF_MinimalPredictionBand` now filters non-finite `STAT` entries before sorting and computes `alpha` from the exact empirical CDF (`alpha = mean(STAT <= Cp)`) while retaining `chist` and `values` from `histcounts(..., 1000, 'Normalization', 'cdf')` for backward compatibility and plotting.
- **Performance Optimizations:** Added a conditional `O(N_fft log N_fft)` symmetric `ifft` fast path in `FRF_pseudoimpulse` and a precomputed squared Euclidean distance matrix (`D_sq`) path in `FRF_permanova` for high-dimensional (`L > N`, `N <= 2000`) datasets.
- **Help Headers & `README.md` Coherence:** Expanded `FRF_pseudoimpulse` help documentation, aligned MIMO (3D matrix and cell-array) and `values` (histogram bin-edge) descriptions across all core function headers, fixed broken Markdown code fences and example descriptions in `README.md`, and stripped a stray UTF-8 BOM and comment/LaTeX artifacts in example scripts.

### Fixed
- **Confidence Band `Cp` Typo & Zero-Variance Safeguards:** Fixed the `Cp` variable typo in `FRF_ConfidenceBand` and `FRF_ConfidenceBandDifference` (`band = [avg - Cc*sigma; avg + Cc*sigma]`), added `sb(sb == 0) = 1` guards in bootstrap loops, and ensured `FRF_MinimalPredictionBand` falls back cleanly on zero-variance features where `xt ~= xm` without inflating zero-variance points where `xt == xm`.
- **Heterogeneous MIMO Cell-Array Sample Counts:** `FRF_ConfidenceBand`, `FRF_PredictionBand`, and `FRF_ConfidenceBandDifference` now determine sample counts (`N`, `N1`, `N2`) cleanly for both matrix and 1 x M cell-array MIMO inputs.
- **Strict Validation & Orientation Normalization in `FRF_Plotbands`:** Enforced 1D numeric vector checks on `time` and `avg`, `2 x L` shape checking on `band`, and finite `1 x 3` RGB `[0, 1]` validation on `color`, while normalizing `time` and `avg` to row orientation internally so row (`1 x L`) and column (`L x 1`) inputs plot identically.

### Documentation / Manual Notes
- The LaTeX source for `Manual.pdf` is not stored in this repository; when updating the external manual source and rebuilding `Manual.pdf`, please reflect:
  - `FRF_pseudoimpulse` returning `L x 1` column vectors for both `x` and `t` (and its conditional symmetric `ifft` fast path).
  - Exact empirical quantile/CDF computation for `Cc`, `Cp`, and `FRF_MinimalPredictionBand`'s `alpha` (clarifying that `chist` and `values` remain 1000-bin histogram outputs for visualization/compatibility).
  - Updated `FRF_Plotbands` input validation (`2 x L` `band`, `1 x 3` RGB `color` in `[0, 1]`, and row/column vector support for `time` and `avg`).

---

## [Unreleased / Current Update] - 2026-03-09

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
* **Reference Manual (Zenodo):** [https://zenodo.org/records/18924563](https://zenodo.org/records/18924563)