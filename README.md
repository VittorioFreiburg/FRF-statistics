# FRF-statistics

[![DOI](https://zenodo.org/badge/1174309993.svg)](https://doi.org/10.5281/zenodo.22747031)
> **Executive Summary**
> `FRF-statistics` is a general-purpose MATLAB library designed for the non-parametric statistical evaluation of functional data, particularly focusing on Frequency Response Functions (FRFs). It facilitates the robust transformation of MIMO system FRFs into Pseudo-Impulse Response (PIR) Supervectors, enabling direct and rigorous comparison of dynamic behaviors across different operating conditions. By leveraging this framework, researchers can successfully overcome the multiple comparisons problem in multivariate dynamic evaluations to conduct advanced distance-based statistical tests on complex control systems.

## Core Capabilities
- **FRF-to-PIR Transformation:** Robust mathematical conversion of Frequency Response Functions into Pseudo-Impulse Response (PIR) Supervectors for time-domain statistical analysis.
- **Distance Matrix Computation:** Calculation of Euclidean distance matrices and other relevant metrics to quantify structural dissimilarities between system states.
- **Non-Parametric Statistical Testing:** Full algorithmic support for distance-based non-parametric tests, including PERMANOVA and PERMDISP, to evaluate multivariate variance and group dispersion.
- **MIMO System Scalability:** An architecture specifically designed for handling Multi-Input Multi-Output dynamic evaluations without inflating Type I error rates.

---
## Overview
This repository contains a comprehensive MATLAB library for the statistical analysis of Frequency Response Functions (FRFs). Performing statistics directly on complex numbers in the frequency domain is mathematically cumbersome and often non-intuitive. 

This library solves that problem by transforming complex frequency-domain data into time-domain Pseudo Impulse Responses (PIRs). Once in the time domain, it leverages non-parametric bootstrapping techniques to facilitate robust statistical evaluation without assuming a strict normal distribution of the data.

*Note: This repository is the official, actively maintained continuation of the FRF Statistics Library originally developed at Uniklinik Freiburg ( https://github.com/mcufidim/FRF-statistics )

## Key Features
* **Confidence & Prediction Bands:** Compute statistically rigorous boundaries for expected average behavior and individual future measurements.
* **Unpaired Group Comparisons:** Test for significant differences between independent groups of FRFs.
* **MIMO System Analysis & Fast Linear Synthesis:** Concatenate Multi-Input Multi-Output arrays into combined "Supervectors", with optional precomputed synthesis matrices (`FRF_SynthesisMatrix`) for high-throughput batch or streaming workloads.
* **PERMANOVA & PERMDISP Testing:** Perform Permutational Multivariate Analysis of Variance (`FRF_permanova`) with optional homogeneity-of-dispersion testing (`p_disp`) to distinguish mean shifts from unequal within-group spread.
* **Sample Evaluation & Cached Monitoring:** Calculate exact empirical probabilities (`FRF_pdf`), minimal encompassing prediction bands (`FRF_MinimalPredictionBand`), or $O(\log K)$ single-sample/batch abnormality scores against a pre-calibrated prediction band (`FRF_ScoreFromCache`) without repeated bootstrapping.

## Installation
This library relies entirely on standard MATLAB functions and requires no external toolboxes. To install:
1. Clone or download this repository.
2. Add the folder to your MATLAB path:
```matlab
addpath('C:\Path\To\Your\Download\FRF_Statistics_Library');
savepath; % Optional: saves the path for future sessions
```

## Quick Start
Here is a minimal working example to generate mock FRF data and calculate a 95% confidence band:

```matlab
% 1. Setup mock frequency vector and parameters
sf = 100;                 % Sampling frequency (Hz)
sample_time = 1/sf;       % Sample time
phi = 0.5:0.5:10;         % Frequencies from 0.5 to 10 Hz
N_samples = 15;           % Number of subjects/trials

% 2. Generate mock complex FRF data (N_samples x Length of phi)
mock_FRFs = complex(rand(N_samples, length(phi)) + 1, ...
                    rand(N_samples, length(phi)) - 0.5);

% 3. Calculate the 95% Confidence Band (alpha = 0.95, 1000 bootstraps)
alpha = 0.95;
B = 1000;
[avg, sigma, band, Cc] = FRF_ConfidenceBand(mock_FRFs, phi, sample_time, alpha, B);

% 4. Generate a time vector and plot
[~, time] = FRF_Supervector(mock_FRFs(1,:), phi, sample_time);
figure;
FRF_Plotbands(time, avg, band, [0 0.4 0.7]);
title('95% Confidence Band for Average PIR');
xlabel('Time (s)');
ylabel('Amplitude');
```

## Example Scripts
To help you get started with real analysis pipelines, this repository includes four detailed example scripts:

- `SCRIPT_Example.m`: Demonstrates frequency-domain Bode visualization, bootstrap prediction band computation (`FRF_PredictionBand`) on `SET1.mat`, and time-domain evaluation of test samples (`FRF_All.mat`).
- `SCRIPT_Example_MIMO.m`: Expands the workflow to multidimensional MIMO arrays, pairwise unpaired group comparisons (`FRF_ConfidenceBandDifference`), and global PERMANOVA (`FRF_permanova`).
- `SCRIPT_MinBandExample.m`: Focuses on evaluating a single test sample against a baseline, calculating minimal encompassing prediction bands (`FRF_MinimalPredictionBand`) and exact empirical probabilities (`FRF_pdf`).
- `SCRIPT_CachedMonitoring_and_PERMDISP.m`: Demonstrates exact linear PIR synthesis (`FRF_SynthesisMatrix`), cached $O(\log K)$ stream/batch anomaly scoring (`FRF_ScoreFromCache`), PERMANOVA with optional PERMDISP (`p_disp`), and non-fatal DC guardrail warnings.

## Documentation
A comprehensive Reference Manual ([`Manual.pdf`](Manual.pdf)) and its LaTeX source files ([`docs/Manual.tex`](docs/Manual.tex), [`docs/references.bib`](docs/references.bib)) are included in this repository. It provides a didactic, step-by-step explanation of every function, its parameters, and the underlying statistical theory.

## How to Cite
If you use this library in your research, please cite the software archive (Zenodo Concept DOI [`10.5281/zenodo.22747031`](https://doi.org/10.5281/zenodo.22747031), see [`CITATION.cff`](CITATION.cff)) and/or the Reference Manual directly:

```bibtex
@techreport{lippi2026frfmanual,
  title       = {Statistical Analysis of Frequency Response Functions: A MATLAB Library Reference Manual},
  author      = {Lippi, Vittorio},
  year        = {2026},
  month       = {December},
  type        = {Technical Report},
  institution = {Calejo},
  doi         = {10.5281/zenodo.18888166},
  url         = {https://doi.org/10.5281/zenodo.18888166}
}
```
Depending on the specific methodologies utilized from this library, please also consider citing the primary research papers where these algorithms were introduced:

Bootstrapping & PIR Transformation: Lippi, V. (2025). Bootstrap Prediction and Confidence Bands for Frequency Response Functions in Posturography. Experimental Techniques.

Unpaired Testing: Lippi, V. (2025). Unpaired Test for the Comparison of Frequency Response Functions Groups. arXiv preprint arXiv:2505.23778.

MIMO & PERMANOVA: Lippi, V., Johard, L., & Landucci, G. (2026). MIMO and Multi-Group Comparison Problem in Process Control... ICINCO (Under Review).

License
GNU GENERAL PUBLIC LICENSE Version 3, 29 June 2007
---
## Related Concepts & Keywords
Functional Data Analysis, Closed-Loop System Identification, MATLAB FRF, Pseudo-Impulse Response, Non-Parametric Statistics, PERMANOVA, PERMDISP, Multiple Comparisons Problem, MIMO Dynamics.
