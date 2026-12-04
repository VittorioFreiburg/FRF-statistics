function h = FRF_Plotbands(time, avg, band, color)
% FRF_PLOTBANDS Plots average PIR and statistical confidence/prediction bands.
%
%   h = FRF_Plotbands(time, avg, band, color) plots the average Pseudo 
%   Impulse Response (PIR) as a solid line and its corresponding statistical 
%   boundaries (confidence or prediction bands) as dash-dotted lines.
%
%   INPUTS:
%       time  : A 1D numeric vector (1xL or Lx1) containing the time steps for the x-axis.
%       avg   : A 1D numeric vector (1xL or Lx1) containing the average PIR values.
%               Must have the exact same length L as 'time'.
%       band  : A 2xL numeric matrix containing the boundary values, where L is 
%               the length of 'time'. Row 1 must be the lower bound and 
%               Row 2 must be the upper bound.
%       color : A 1x3 RGB vector (e.g., [0 0.4 0.7] for blue) with finite values
%               in [0, 1] defining the base color of the plot. The average line
%               will automatically be plotted in a slightly darker/muted shade.
%
%   OUTPUTS:
%       h     : The handle to the current figure (gcf).
%
%   EXAMPLE:
%       % After computing a 95% confidence band:
%       [avg, sigma, band, Cc] = FRF_ConfidenceBand(FRFs, phi, dt, 0.95, 1000);
%       
%       figure;
%       FRF_Plotbands(t, avg, band, [0 0.4 0.7]); % Plot in blue
%       xlabel('Time (s)'); ylabel('Amplitude');
%       title('System Response with 95% Confidence Band');
%
%   NOTES:
%       - This function automatically applies 'hold on' to the current axes (gca).
%       - Accepts both row (1xL) and column (Lx1) vectors for 'time' and 'avg'.
%       - Enforces strict dimension and color validation prior to plotting.

% --- INPUT VALIDATION ---
if ~isnumeric(time) || ~isvector(time) || ~isnumeric(avg) || ~isvector(avg)
    error('FRF_Plotbands:InvalidVectorInput', ...
        'FRF Error: ''time'' and ''avg'' must be 1D numeric vectors.');
end

L = numel(time);
if numel(avg) ~= L
    error('FRF_Plotbands:LengthMismatch', ...
        'FRF Error: The time vector (%d) and average vector (%d) must be the exact same length.', ...
        L, numel(avg));
end

if ~isnumeric(band) || ~ismatrix(band) || ~isequal(size(band), [2, L])
    error('FRF_Plotbands:InvalidBandSize', ...
        'FRF Error: ''band'' must be a 2x%d numeric matrix (Row 1: Lower, Row 2: Upper).', L);
end

if ~isnumeric(color) || ~isreal(color) || ~isequal(size(color), [1, 3]) || ...
        any(~isfinite(color)) || any(color < 0) || any(color > 1)
    error('FRF_Plotbands:InvalidColor', ...
        'FRF Error: ''color'' must be a 1x3 RGB vector with finite values in [0, 1].');
end

% Normalize to row vectors so row (1xL) and column (Lx1) inputs behave identically
time_row = time(:).';
avg_row  = avg(:).';

h = gcf;
ax = gca;
plot(ax, time_row, avg_row, 'Color', color/2, 'LineWidth', 2);
hold(ax, 'on');
plot(ax, time_row, band(1, :), 'Color', color, 'LineWidth', 1.5, 'LineStyle', '-.');
plot(ax, time_row, band(2, :), 'Color', color, 'LineWidth', 1.5, 'LineStyle', '-.');