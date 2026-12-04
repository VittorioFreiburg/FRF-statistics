function [avg,sigma,band,Cp,chist,values,alpha] = FRF_MinimalPredictionBand(X,FRFs,phi,sample_time,B)
% FRF_MINIMALPREDICTIONBAND Computes the minimum threshold to encompass a tested FRF.
%
%   [avg, sigma, band, Cp, chist, values, alpha] = FRF_MinimalPredictionBand(X, FRFs, phi, dt, B)
%   evaluates how abnormal a specific tested sample (X) is compared to a baseline 
%   population (FRFs). It calculates the tightest possible boundary level (alpha) 
%   needed so that the tested sample just barely fits inside the band.
%
%   INPUTS:
%       X           : The single complex FRF test sample to be evaluated (1 x F).
%                     Also supports MIMO 3D arrays (1 x F x M) or 1 x M cell arrays.
%       FRFs        : The baseline/historical complex FRF data (N x F).
%                     Also supports MIMO 3D arrays (N x F x M) or 1 x M cell arrays.
%       phi         : Vector of evaluated frequencies (in Hz). Can be a cell array
%                     for heterogeneous MIMO data.
%       sample_time : Time step resolution (dt) for internal PIR conversion.
%       B           : Number of bootstrap iterations.
%
%   OUTPUTS:
%       avg         : The baseline average PIR.
%       sigma       : The measure of baseline variation (standard deviation).
%       band        : A 2-row matrix containing the boundaries of the band 
%                     (Row 1: Lower bound, Row 2: Upper bound) scaled precisely to X.
%       Cp          : The minimal threshold constant required to include X.
%       chist       : The cumulative histogram of the bootstrap statistics.
%       values      : The bin-edge threshold values corresponding to 'chist'
%                     (not raw PIR trajectories).
%       alpha       : The exact empirical CDF probability level associated with
%                     encompassing X, computed as mean(STAT <= Cp) (e.g., an alpha
%                     of 0.99 means X is highly abnormal). 'chist' and 'values'
%                     are retained for plotting and backward compatibility.

    % --- UNIVERSAL DATA INGESTION ---
    % xt will be 1 x L (where L is time steps * channels)
    [xt, ~] = FRF_Supervector(X, phi, sample_time);
    
    % yt will be N x L
    [yt, ~] = FRF_Supervector(FRFs, phi, sample_time);

    N = size(yt, 1);

    % Baseline statistics
    xm = mean(yt, 1);
    sx = std(yt, 0, 1);
    
    % Safety: Prevent division by zero if a channel has zero variance
    sx_safe = sx;
    sx_safe(sx_safe == 0) = 1;

    %% --- VECTORIZED BOOTSTRAP LOOP ---
    STAT = zeros(N, B);

    for b = 1:B 
        % Resample with replacement
        resamp = randi(N, 1, N);
        yb = yt(resamp, :);
        
        xb = mean(yb, 1);
        sb = std(yb, 0, 1);
        sb(sb == 0) = 1; % Safety against zero variance in bootstrap sample
        
        % Vectorized calculation of studentized max deviation 
        % Computes all N deviations simultaneously across all L features
        STAT(:, b) = max(abs(yt - xb) ./ sb, [], 2);
    end

    %% --- HISTOGRAM & THRESHOLD ---
    % Flatten, filter non-finite values, and sort the statistic
    STAT = STAT(:)';
    STAT = STAT(isfinite(STAT));
    if isempty(STAT)
        error('FRF_MinimalPredictionBand:NonFiniteStatistic', ...
            'All bootstrap statistics are non-finite.');
    end
    STAT = sort(STAT);
    [chist, values] = histcounts(STAT, 1000, 'Normalization', 'cdf');

    % Find the minimal Cp required to encompass the specific test sample X
    Cp = max(abs(xt - xm) ./ sx_safe);

    % Compute exact empirical CDF level (robust to heavy-tailed bootstrap outliers)
    alpha = mean(STAT <= Cp);

    avg = xm;
    sigma = sx;

    % Use true sigma where positive or where test matches constant baseline;
    % fall back to 1 (matching sx_safe) only where baseline variance is zero
    % and xt differs from xm, so band always encompasses xt without inflating
    % zero-variance points where xt == xm.
    sx_band = sx;
    sx_band(sx == 0 & xt ~= xm) = 1;

    % The band automatically scales to physical units (SISO) or raw concatenated units (MIMO)
    band = [avg - Cp*sx_band; avg + Cp*sx_band]; % Row 1: Lower bound, Row 2: Upper bound
end