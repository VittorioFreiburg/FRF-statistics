%% SCRIPT_CachedMonitoring_and_PERMDISP.m
% Demonstrates the v1.2.0 upgrades to the FRF-statistics library:
%   1) FRF_SynthesisMatrix : Exact linear FRF-to-PIR synthesis (SISO & MIMO)
%   2) FRF_ScoreFromCache  : O(log K) cached anomaly scoring vs. re-bootstrapping
%   3) FRF_permanova(..., p_disp) : Optional 5th-output PERMDISP dispersion check
%   4) Non-fatal DC (0 Hz) guardrail warning in FRF_pseudoimpulse / FRF_Supervector
%
% Uses only standard MATLAB functions (no external toolboxes required).

clc; clear; close all;
rng(42);

fprintf('=================================================================\n');
fprintf('  FRF-statistics v1.2.0 Feature & Benchmark Demonstration\n');
fprintf('=================================================================\n\n');

%% 1. Exactness & Speedup of FRF_SynthesisMatrix (SISO, 3D MIMO, Cell MIMO)
phi = 0.5:0.5:10;          % 20 frequencies (0.5 to 10 Hz, no 0 Hz DC)
sf  = 100;                 % 100 Hz sampling rate
dt  = 1 / sf;
N   = 200;
M   = 3;

% --- 1a. SISO ---
FRF_siso = complex(randn(N, numel(phi)) + 1.0, randn(N, numel(phi)) * 0.5);
[W_siso, t_siso] = FRF_SynthesisMatrix(phi, dt);
tic; S_ref_siso = FRF_Supervector(FRF_siso, phi, dt); t_sv_siso = toc;
tic; S_mat_siso = [real(FRF_siso), imag(FRF_siso)] * W_siso.'; t_w_siso = toc;
err_siso = max(abs(S_ref_siso(:) - S_mat_siso(:)));

% --- 1b. 3D MIMO ---
FRF_mimo = complex(randn(N, numel(phi), M) + 1.0, randn(N, numel(phi), M) * 0.5);
[W_mimo, ~] = FRF_SynthesisMatrix(phi, dt, M);
tic; S_ref_mimo = FRF_Supervector(FRF_mimo, phi, dt); t_sv_mimo = toc;
tic;
feat_mimo = [real(FRF_mimo(:,:,1)), imag(FRF_mimo(:,:,1)), ...
             real(FRF_mimo(:,:,2)), imag(FRF_mimo(:,:,2)), ...
             real(FRF_mimo(:,:,3)), imag(FRF_mimo(:,:,3))];
S_mat_mimo = feat_mimo * W_mimo.';
t_w_mimo = toc;
err_mimo = max(abs(S_ref_mimo(:) - S_mat_mimo(:)));

% --- 1c. Heterogeneous Cell-Array MIMO ---
phi_het = {0.5:0.5:5, 1.0:1.0:10};
dt_het  = [1/50, 1/100];
FRF_het = {complex(randn(20, numel(phi_het{1})), randn(20, numel(phi_het{1}))), ...
           complex(randn(20, numel(phi_het{2})), randn(20, numel(phi_het{2})))};
[W_het, ~] = FRF_SynthesisMatrix(phi_het, dt_het);
S_ref_het  = FRF_Supervector(FRF_het, phi_het, dt_het);
S_mat_het  = [real(FRF_het{1}), imag(FRF_het{1}), real(FRF_het{2}), imag(FRF_het{2})] * W_het.';
err_het    = max(abs(S_ref_het(:) - S_mat_het(:)));

fprintf('[1] FRF_SynthesisMatrix Exactness & Speedup (N = %d samples)\n', N);
fprintf('    SISO     max |diff| = %.2e | Supervector: %.2f ms vs W: %.2f ms (%.1fx faster)\n', ...
    err_siso, 1e3*t_sv_siso, 1e3*t_w_siso, t_sv_siso / max(t_w_siso, 1e-9));
fprintf('    3D MIMO  max |diff| = %.2e | Supervector: %.2f ms vs W: %.2f ms (%.1fx faster)\n', ...
    err_mimo, 1e3*t_sv_mimo, 1e3*t_w_mimo, t_sv_mimo / max(t_w_mimo, 1e-9));
fprintf('    CellMIMO max |diff| = %.2e\n\n', err_het);

%% 2. Cached Scoring (FRF_ScoreFromCache) vs. Repeated Bootstrapping
% Calibrate baseline prediction band ONCE (e.g., historical normal operation)
N_base = 30;
FRF_base = complex(1.0 + 0.15 * randn(N_base, numel(phi), M), ...
                  -0.3 + 0.15 * randn(N_base, numel(phi), M));
alpha_warn = 0.90;
B_boot     = 1000;

[avg, sigma, band, Cp, chist, values] = FRF_PredictionBand(FRF_base, phi, dt, alpha_warn, B_boot);

% Generate 50 incoming monitoring samples: first 25 nominal, last 25 anomalous
N_stream = 50;
X_stream = complex(1.0 + 0.15 * randn(N_stream, numel(phi), M), ...
                  -0.3 + 0.15 * randn(N_stream, numel(phi), M));
X_stream(26:end, :, 2) = X_stream(26:end, :, 2) + 0.45; % Shift in Channel 2

% Compare accuracy on one nominal and one anomalous sample against FRF_MinimalPredictionBand
tic;
[~, ~, ~, Cp_nom_ref, ~, ~, alpha_nom_ref] = ...
    FRF_MinimalPredictionBand(X_stream(1,:,:), FRF_base, phi, dt, B_boot);
t_minband_single = toc;
[~, ~, ~, Cp_ano_ref, ~, ~, alpha_ano_ref] = ...
    FRF_MinimalPredictionBand(X_stream(40,:,:), FRF_base, phi, dt, B_boot);

% Warm up JIT for fair timing comparison
[~, ~, ~, ~] = FRF_ScoreFromCache(X_stream(1,:,:), avg, sigma, band, chist, values, phi, dt, W_mimo);
[~] = [real(FRF_siso(1,:)), imag(FRF_siso(1,:))] * W_siso.';

% Score all 50 samples from cache using precomputed W
tic;
[alpha_cached, z_cached, oob_cached, ~] = ...
    FRF_ScoreFromCache(X_stream, avg, sigma, band, chist, values, phi, dt, W_mimo);
t_cache_batch = toc;

fprintf('[2] FRF_ScoreFromCache (Batch of %d MIMO Samples, B = %d)\n', N_stream, B_boot);
fprintf('    Nominal sample #1 : FRF_MinimalPredictionBand alpha = %.4f (Cp=%.3f) | Cached alpha = %.4f (z=%.3f)\n', ...
    alpha_nom_ref, Cp_nom_ref, alpha_cached(1), z_cached(1));
fprintf('    Anomalous sample #40: FRF_MinimalPredictionBand alpha = %.4f (Cp=%.3f) | Cached alpha = %.4f (z=%.3f)\n', ...
    alpha_ano_ref, Cp_ano_ref, alpha_cached(40), z_cached(40));
fprintf('    Detection rate at alpha_warn=%.2f: Nominal OOB = %d/25 | Anomalous OOB = %d/25\n', ...
    alpha_warn, sum(any(oob_cached(1:25,:), 2)), sum(any(oob_cached(26:end,:), 2)));
fprintf('    Runtime: 1 sample via FRF_MinimalPredictionBand = %.2f ms | %d samples via FRF_ScoreFromCache = %.2f ms (%.0fx per-sample speedup)\n\n', ...
    1e3*t_minband_single, N_stream, 1e3*t_cache_batch, (t_minband_single * N_stream) / max(t_cache_batch, 1e-9));

%% 3. PERMANOVA with Optional 5th Output: PERMDISP (Homogeneity of Dispersion)
N_g = 20;
grp = [ones(N_g, 1); 2*ones(N_g, 1); 3*ones(N_g, 1)];
B_perm = 999;

% Scenario A: Distinct group means, equal within-group variance
G_A = cat(1, ...
    complex(1.0 + 0.2*randn(N_g, numel(phi), 2), 0.2*randn(N_g, numel(phi), 2)), ...
    complex(1.4 + 0.2*randn(N_g, numel(phi), 2), 0.2*randn(N_g, numel(phi), 2)), ...
    complex(0.6 + 0.2*randn(N_g, numel(phi), 2), 0.2*randn(N_g, numel(phi), 2)));
[p_A, F_A, R2_A, ~, p_disp_A] = FRF_permanova(G_A, grp, phi, dt, B_perm);

% Scenario B: Identical group means, strongly unequal within-group dispersion
G_B = cat(1, ...
    complex(1.0 + 0.10*randn(N_g, numel(phi), 2), 0.10*randn(N_g, numel(phi), 2)), ...
    complex(1.0 + 0.10*randn(N_g, numel(phi), 2), 0.10*randn(N_g, numel(phi), 2)), ...
    complex(1.0 + 0.90*randn(N_g, numel(phi), 2), 0.90*randn(N_g, numel(phi), 2)));
[p_B, F_B, R2_B, ~, p_disp_B] = FRF_permanova(G_B, grp, phi, dt, B_perm);

fprintf('[3] FRF_permanova + Optional PERMDISP (5th Output, B = %d)\n', B_perm);
fprintf('    Scenario A (Mean shift, equal spread)   : PERMANOVA p = %.4f (F=%.2f, R2=%.3f) | PERMDISP p_disp = %.4f\n', ...
    p_A, F_A, R2_A, p_disp_A);
fprintf('    Scenario B (Same mean, unequal spread)  : PERMANOVA p = %.4f (F=%.2f, R2=%.3f) | PERMDISP p_disp = %.4f\n\n', ...
    p_B, F_B, R2_B, p_disp_B);

%% 4. Non-Fatal DC (0 Hz) Guardrail Warning (Single Emission Across Batch)
fprintf('[4] Non-Fatal Guardrail Warning Check (0 Hz included in phi):\n');
phi_dc = [0, phi];
FRF_dc = complex(randn(10, numel(phi_dc)), randn(10, numel(phi_dc)));
lastwarn('');
[S_dc, ~] = FRF_Supervector(FRF_dc, phi_dc, dt);
[wmsg, wid] = lastwarn;
fprintf('    Warning ID triggered once: %s (PIR size: %d x %d)\n', wid, size(S_dc, 1), size(S_dc, 2));
