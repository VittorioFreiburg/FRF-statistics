function [x,t] = FRF_pseudoimpulse(y,F,sf)
% FRF_PSEUDOIMPULSE Reconstructs a time-domain Pseudo Impulse Response (PIR) from FRF components.
%
%   [x, t] = FRF_pseudoimpulse(y, F, sf) reconstructs the real time-domain
%   signal x(t) = sum_i (real(y(i))*cos(2*pi*F(i)*t) - imag(y(i))*sin(2*pi*F(i)*t))
%   over one fundamental period 1/bf determined from the frequency grid F.
%   Automatically uses an exact O(N_fft log N_fft) symmetric IFFT fast path
%   when the frequency grid aligns with an integer-period FFT grid, and falls
%   back to direct trigonometric summation otherwise.
%
%   INPUTS:
%       y  : Complex FRF values (vector of length n).
%       F  : Vector of evaluated frequencies (in Hz).
%       sf : Sampling frequency (Hz), i.e., 1 / sample_time.
%
%   OUTPUTS:
%       x  : Reconstructed time-domain PIR (L x 1 column vector).
%       t  : Corresponding time vector in seconds (L x 1 column vector).

% Guardrail: non-fatal warning when 0 Hz (DC) is included
if any(F == 0)
    warning('FRF_pseudoimpulse:ZeroFrequencyDC', ...
        ['Frequency vector F contains 0 Hz (DC). DC components can introduce ' ...
         'artificial static offsets in time-domain PIRs; consider filtering out ' ...
         '0 Hz unless static offset retention is intentional.']);
end

% Define tolerance for floating-point GCD calculation
F_pos = F(F > 0);
if isempty(F_pos)
    bf = sf;
else
    f_min = min(F_pos);
    tol = min(1e-6, 1e-6 * f_min);
    if max(abs(F(:) / f_min - round(F(:) / f_min))) < 1e-9
        % Exact uniform harmonic multiples avoid floating-point GCD drift
        bf = f_min;
    else
        % Find the fundamental frequency (bf) using the local helper function
        bf = numeric_gcd(F_pos, tol);
        % Fallback: if frequencies are truly irrational/incommensurate, bf approaches 0.
        % We cap it to prevent infinite time vectors.
        if bf < tol
            bf = f_min;
        end
    end
end

% Define the time vector based on the period (1/bf) and sampling rate (1/sf)
step = 1/sf;
t = (0:step:(1/bf)).';

% Guardrail: non-fatal warning if incommensurate frequencies yield an unusually long PIR
if length(t) > 1e5
    warning('FRF_pseudoimpulse:LargeTimeVector', ...
        ['Reconstructed PIR has %d time samples (fundamental frequency bf = %.3e Hz). ' ...
         'Non-commensurate floating-point frequency spacing can inflate memory usage; ' ...
         'consider rounding F to a common frequency resolution.'], length(t), bf);
end

n = length(F);

% Check applicability & convenience of O(N_fft log N_fft) inverse FFT path
N_fft = round(sf / bf);
is_int_period = (N_fft >= 2) && (abs(sf / bf - N_fft) < 1e-9 * max(1, N_fft)) && ...
                (length(t) == N_fft + 1 || length(t) == N_fft);
is_convenient = (n >= 32) && (n > 2 * log2(N_fft)) && (N_fft <= 2^24);

use_ifft = false;
if is_int_period && is_convenient
    k_est = F(:) * (N_fft / sf);
    k_idx = round(k_est);
    if all(abs(k_est - k_idx) < 1e-9) && all(k_idx >= 0) && all(k_idx <= floor(N_fft / 2))
        use_ifft = true;
    end
end

if use_ifft
    % Exact O(N_fft log N_fft) reconstruction matching:
    %   x(t) = sum_{i=1}^n [ real(y(i))*cos(2*pi*F(i)*t) - imag(y(i))*sin(2*pi*F(i)*t) ]
    X_sym = complex(zeros(N_fft, 1));
    y_col = y(:);
    is_dc = (k_idx == 0);
    if mod(N_fft, 2) == 0
        is_nyq = (k_idx == N_fft / 2);
    else
        is_nyq = false(size(k_idx));
    end
    is_int = ~is_dc & ~is_nyq;

    if any(is_dc)
        X_sym(1) = sum(real(y_col(is_dc)));
    end
    if any(is_nyq)
        X_sym(N_fft / 2 + 1) = sum(real(y_col(is_nyq)));
    end
    if any(is_int)
        k_pos = k_idx(is_int);
        y_pos = y_col(is_int);
        X_sym = X_sym ...
            + complex(accumarray(k_pos + 1, 0.5 * real(y_pos), [N_fft, 1]), ...
                      accumarray(k_pos + 1, 0.5 * imag(y_pos), [N_fft, 1])) ...
            + complex(accumarray(N_fft - k_pos + 1, 0.5 * real(y_pos), [N_fft, 1]), ...
                      accumarray(N_fft - k_pos + 1, -0.5 * imag(y_pos), [N_fft, 1]));
    end

    x_period = N_fft * ifft(X_sym, N_fft, 'symmetric');
    if length(t) == N_fft + 1
        x = [x_period(:); x_period(1)];
    else
        x = x_period(:);
    end
else
    x = zeros(size(t)); % Pre-allocate x for speed

    % Manual Inverse Fourier Transform (Time-domain reconstruction)
    for i = 1:n
        x = x + real(y(i))*cos(2*pi*F(i)*t) - imag(y(i))*sin(2*pi*F(i)*t);
    end
end

end % <-- End of the main function


%% ========================================================================
%  LOCAL FUNCTIONS
%  ========================================================================

function g = numeric_gcd(numbers, tol)
% NUMERIC_GCD Finds the greatest common divisor of an array of real numbers
% within a specified floating-point tolerance.

    g = numbers(1);
    for i = 2:length(numbers)
        a = g;
        b = numbers(i);
        
        % Euclidean algorithm adapted for floating-point numbers
        while b > tol
            temp = mod(a, b);
            a = b;
            b = temp;
        end
        g = a;
    end
end