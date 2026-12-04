function [avg,sigma,band,Cc,chist,values] = FRF_ConfidenceBand(FRFs,phi,sample_time,alpha,B)
% FRF_CONFIDENCEBAND Calculates a non-parametric bootstrap confidence band.
%
%   [avg, sigma, band, Cc, chist, values] = FRF_ConfidenceBand(FRFs, phi, dt, alpha, B)
%   estimates the true average behavior of a system and generates statistical 
%   boundaries (confidence bands) indicating where the population mean lies. 
%   It utilizes a resampling bootstrap technique on the time-domain Pseudo 
%   Impulse Responses (PIRs).
%
%   INPUTS:
%       FRFs        : Complex frequency response data (N samples x F frequencies).
%                     Fully supports 3D matrices (N x F x M) and 1 x M cell arrays
%                     for MIMO systems.
%       phi         : Vector of evaluated frequencies (in Hz). Can be a cell array
%                     for heterogeneous MIMO data.
%       sample_time : Time step resolution (dt) for the internal PIR conversion.
%       alpha       : The desired statistical significance level (e.g., 0.95 
%                     for a 95% confidence band).
%       B           : Number of bootstrap iterations (e.g., 1000). Higher 
%                     values increase boundary precision but take longer to compute.
%
%   OUTPUTS:
%       avg         : The mean Pseudo Impulse Response across all samples.
%       sigma       : The standard deviation of the samples.
%       band        : A 2-row matrix defining the statistical boundaries:
%                     - Row 1: The Lower Bound (Floor)
%                     - Row 2: The Upper Bound (Ceiling)
%       Cc          : The threshold multiplier constant derived from the bootstrap.
%       chist       : The cumulative histogram of the bootstrap statistics.
%       values      : The bin-edge threshold values corresponding to 'chist'
%                     (not raw PIR trajectories).
%
%   EXAMPLE:
%       % Compute a 95% confidence band using 1000 bootstraps
%       [avg, ~, band, ~] = FRF_ConfidenceBand(my_data, freqs, 0.01, 0.95, 1000);
%
%   NOTES:
%       This function relies on FRF_Supervector to convert frequency data 
%       into the time domain prior to computing the statistics. Ensure your 
%       data does not contain unwanted 0 Hz DC offsets.

[yt, ~] = FRF_Supervector(FRFs, phi, sample_time);
N = size(yt, 1); % number of FRFs

xm = mean(yt, 1);
sx = std(yt, 0, 1);


% Pre-allocate
STAT = zeros(1, B);

for b = 1:B 
    % 1. Resample with replacement
    resamp = randi(N, 1, N);
    yb = yt(resamp, :);
    
    % 2. Calculate Bootstrap statistics
    xb = mean(yb, 1);
    sb = std(yb, 0, 1);
    sb(sb == 0) = 1; % Safety against zero variance in bootstrap sample
    
    % 3. Calculate maximum deviation of the means
    STAT(b) = max(abs(xm - xb) ./ sb);
end


%% Histogram

STAT = STAT(isfinite(STAT));
if isempty(STAT)
    error('FRF_ConfidenceBand:NonFiniteStatistic', ...
        'All bootstrap statistics are non-finite.');
end
STAT = sort(STAT);
%H=histogram(STAT,1000,'Normalization','cdf','Edgecolor','none')
[chist, values] = histcounts(STAT, 1000, 'Normalization', 'cdf');
n_stat = numel(STAT);
pos_q = 1 + (n_stat - 1) * alpha;
lo_q = max(1, min(n_stat, floor(pos_q)));
hi_q = max(1, min(n_stat, ceil(pos_q)));
frac_q = pos_q - floor(pos_q);
Cc = STAT(lo_q) * (1 - frac_q) + STAT(hi_q) * frac_q;

avg=xm;
sigma=sx;

band = [avg - Cc*sigma; avg + Cc*sigma]; % Row 1: Lower bound, Row 2: Upper bound

end

