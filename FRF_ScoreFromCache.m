function [alpha_min, z_max, out_of_bounds, pir_test] = FRF_ScoreFromCache(X, avg, sigma, band, chist, values, phi, sample_time, W)
% FRF_SCOREFROMCACHE Scores new FRF/PIR samples against a cached prediction band.
%
%   [alpha_min, z_max, out_of_bounds, pir_test] = ...
%       FRF_ScoreFromCache(X, avg, sigma, band, chist, values, phi, sample_time)
%   [alpha_min, z_max, out_of_bounds, pir_test] = ...
%       FRF_ScoreFromCache(X, avg, sigma, band, chist, values, phi, sample_time, W)
%   [alpha_min, z_max, out_of_bounds, pir_test] = ...
%       FRF_ScoreFromCache(pir_input, avg, sigma, band, chist, values)
%
%   Evaluates one or more test observations against baseline statistics
%   already computed once by FRF_PredictionBand, avoiding repeated O(B)
%   bootstrap resampling per test sample. Empirical abnormality levels
%   (alpha_min) are obtained in O(log K) via piecewise-linear interpolation
%   on the cached cumulative histogram (values, chist).
%
%   INPUTS:
%       X           : New complex FRF sample(s) (N_test x F for SISO,
%                     N_test x F x M for MIMO, or 1 x M cell array), OR
%                     precomputed real PIR Supervector(s) (N_test x L) when
%                     phi and sample_time are omitted (6-argument form).
%       avg         : Baseline average PIR (1 x L) from FRF_PredictionBand.
%       sigma       : Baseline standard deviation (1 x L) from FRF_PredictionBand.
%       band        : 2 x L prediction band [lower; upper] from FRF_PredictionBand.
%       chist       : 1 x K cumulative histogram from FRF_PredictionBand.
%       values      : 1 x (K + 1) bin edges corresponding to chist.
%       phi         : (Optional) Frequency vector (or cell array) in Hz.
%       sample_time : (Optional) Time step resolution (dt = 1 / sf).
%       W           : (Optional) Precomputed synthesis matrix from
%                     FRF_SynthesisMatrix(phi, sample_time, M) for fast
%                     matrix-product PIR synthesis without trigonometric calls.
%
%   OUTPUTS:
%       alpha_min     : N_test x 1 empirical CDF abnormality level in [0, 1]
%                       (tightest prediction-band level encompassing each sample).
%       z_max         : N_test x 1 peak studentized deviation max(|pir-avg|./sigma).
%       out_of_bounds : N_test x L logical matrix marking points outside 'band'.
%       pir_test      : N_test x L reconstructed real PIR Supervector(s).

    % 1. Obtain real PIR Supervector(s) (N_test x L)
    if nargin < 7 || isempty(phi)
        % 6-argument form: X is already a real PIR Supervector
        if isvector(X) && numel(X) == numel(avg)
            pir_test = X(:).';
        else
            pir_test = X;
        end
    elseif nargin >= 9 && ~isempty(W)
        % Fast linear synthesis path using precomputed W
        feat = flatten_complex_channels(X);
        pir_test = feat * W.';
    else
        % Standard library ingestion (supports SISO, 3D MIMO, and cell arrays)
        [pir_test, ~] = FRF_Supervector(X, phi, sample_time);
    end

    % 2. Normalize cached baseline shapes
    avg_row   = avg(:).';
    sigma_row = sigma(:).';
    if size(pir_test, 2) ~= numel(avg_row)
        error('FRF_ScoreFromCache:DimensionMismatch', ...
            'PIR length (%d) does not match cached avg length (%d).', ...
            size(pir_test, 2), numel(avg_row));
    end
    if size(band, 1) ~= 2 || size(band, 2) ~= numel(avg_row)
        error('FRF_ScoreFromCache:BandMismatch', ...
            'band must be a 2 x %d matrix [lower; upper].', numel(avg_row));
    end

    % 3. Studentized peak deviation (matches FRF_MinimalPredictionBand zero-var guard)
    sx_safe = sigma_row;
    sx_safe(sx_safe == 0) = 1;
    z_max = max(abs(pir_test - avg_row) ./ sx_safe, [], 2);

    % 4. Boundary violations (Row 1 = lower, Row 2 = upper)
    out_of_bounds = (pir_test < band(1, :)) | (pir_test > band(2, :));

    % 5. O(log K) empirical CDF lookup on (values, chist)
    %    histcounts(..., 'Normalization', 'cdf') gives K counts for K+1 edges,
    %    with CDF(values(1)) = 0 and CDF(values(k+1)) = chist(k).
    edges = values(:);
    cdf_y = [0; chist(:)];
    if numel(edges) ~= numel(cdf_y)
        % Fallback if caller supplied equal-length (values, chist) vectors
        if numel(edges) == numel(chist)
            cdf_y = chist(:);
        else
            error('FRF_ScoreFromCache:HistogramMismatch', ...
                'Incompatible lengths of values (%d) and chist (%d).', ...
                numel(values), numel(chist));
        end
    end

    % Deduplicate any flat edge ties for interp1 safety
    [edges_u, last_idx] = unique(edges, 'last');
    cdf_u = cdf_y(last_idx);

    alpha_min = zeros(size(z_max));
    if numel(edges_u) == 1
        alpha_min(z_max >= edges_u(1)) = 1;
    else
        in_range = (z_max > edges_u(1)) & (z_max < edges_u(end));
        alpha_min(z_max <= edges_u(1))   = 0;
        alpha_min(z_max >= edges_u(end)) = 1;
        if any(in_range)
            alpha_min(in_range) = interp1(edges_u, cdf_u, z_max(in_range), 'linear');
        end
    end
end

%% ========================================================================
%  LOCAL HELPER
%  ========================================================================

function feat = flatten_complex_channels(X)
% Flattens SISO (N x F), 3D MIMO (N x F x M), or 1 x M cell array into
% N x (2 * sum(F_m)) real matrix [Re(ch1), Im(ch1), Re(ch2), Im(ch2), ...].
    if iscell(X)
        M = numel(X);
        blocks = cell(1, M);
        for m = 1:M
            Xm = X{m};
            blocks{m} = [real(Xm), imag(Xm)];
        end
        feat = cell2mat(blocks);
    elseif ndims(X) == 3
        [~, ~, M] = size(X);
        blocks = cell(1, M);
        for m = 1:M
            Xm = X(:, :, m);
            blocks{m} = [real(Xm), imag(Xm)];
        end
        feat = cell2mat(blocks);
    else
        feat = [real(X), imag(X)];
    end
end
