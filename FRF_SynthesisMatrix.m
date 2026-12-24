function [W, t] = FRF_SynthesisMatrix(phi, sample_time, M)
% FRF_SYNTHESISMATRIX Precomputes the exact linear FRF-to-PIR synthesis matrix.
%
%   [W, t] = FRF_SynthesisMatrix(phi, sample_time)
%   [W, t] = FRF_SynthesisMatrix(phi, sample_time, M)
%   constructs the real linear transformation matrix W such that transforming
%   a complex FRF sample X into its time-domain Pseudo Impulse Response (PIR)
%   Supervector reduces to a single matrix-vector product:
%
%       % For a SISO sample X (1 x F) or batch FRFs (N x F):
%       pir_col = W * [real(X(:)); imag(X(:))];          % L x 1
%       S_batch = [real(FRFs), imag(FRFs)] * W.';        % N x L
%
%   The output matches FRF_pseudoimpulse / FRF_Supervector to machine
%   precision while eliminating repeated trigonometric evaluations and GCD
%   lookups across large batches or continuous monitoring streams.
%
%   INPUTS:
%       phi         : Vector of evaluated frequencies (in Hz) for SISO or
%                     shared-grid MIMO data, or a 1 x M cell array of
%                     frequency vectors for heterogeneous MIMO channels.
%       sample_time : Time step resolution (dt = 1 / sf) as a scalar or a
%                     1 x M vector for heterogeneous MIMO channels.
%       M           : (Optional) Number of MIMO channels when phi is a shared
%                     numeric vector (default: 1, or numel(phi) if cell).
%
%   OUTPUTS:
%       W           : Real synthesis matrix of size L_total x (2 * sum(F_m)).
%                     For MIMO (M > 1), W is block-diagonal across channels.
%       t           : Generated time vector (L x 1 column vector for shared
%                     parameters, or 1 x M cell array of column vectors for
%                     heterogeneous MIMO configurations, matching FRF_Supervector).

    % 1. Normalize channel parameters (matching FRF_Supervector conventions)
    if iscell(phi)
        M_eff = numel(phi);
        phi_cell = phi;
        return_single_t = false;
    else
        if nargin < 3 || isempty(M)
            M_eff = 1;
        else
            M_eff = M;
        end
        phi_cell = repmat({phi}, 1, M_eff);
        return_single_t = true;
    end

    if isscalar(sample_time)
        st_vec = repmat(sample_time, 1, M_eff);
    else
        st_vec = sample_time;
        return_single_t = false;
    end

    if numel(st_vec) ~= M_eff
        error('FRF_SynthesisMatrix:ChannelMismatch', ...
            'Length of sample_time (%d) must match number of channels (%d).', ...
            numel(st_vec), M_eff);
    end

    % 2. Build exact trigonometric synthesis block W_m for each channel
    %    x(t) = sum_i [ real(y_i)*cos(2*pi*F_i*t) - imag(y_i)*sin(2*pi*F_i*t) ]
    W_blocks = cell(1, M_eff);
    t_cell   = cell(1, M_eff);

    for m = 1:M_eff
        F_m = phi_cell{m}(:).';
        sf_m = 1 / st_vec(m);

        % Reuse FRF_pseudoimpulse to guarantee identical time grid t_m
        [~, t_m] = FRF_pseudoimpulse(zeros(1, numel(F_m)), F_m, sf_m);
        t_m = t_m(:);
        t_cell{m} = t_m;

        phase = (2 * pi) * (t_m * F_m);
        W_blocks{m} = [cos(phase), -sin(phase)];
    end

    % 3. Assemble global synthesis matrix (block-diagonal across channels)
    if M_eff == 1
        W = W_blocks{1};
    else
        W = blkdiag(W_blocks{:});
    end

    if return_single_t
        t = t_cell{1};
    else
        t = t_cell;
    end
end
