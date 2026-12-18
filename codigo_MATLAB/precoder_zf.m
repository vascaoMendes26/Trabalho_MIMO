function [W, scaling, g_eff] = precoder_zf(H_est)
% PRECODER_ZF  Computes the Zero-Forcing precoding matrix for MU-MIMO downlink.
%
%   [W, scaling, g_eff] = precoder_zf(H_est)
%
%   The ZF precoder is the right pseudo-inverse of the channel:
%       W_raw = H_est' * inv(H_est * H_est')
%   Precoding matrix is normalized so total transmit power is preserved:
%       trace(W * W') = Mr_total  (average unit power per stream)
%
%   Effective channel under perfect CSI:
%       H_est * W = scaling * eye(Mr_total)
%   Therefore, each stream experiences an effective channel gain of 'scaling'.
%   The receiver must equalize by dividing received symbols by g_eff = scaling.
%
%   Inputs:
%       H_est   - Estimated channel matrix, size (Mr_total x Mt) for one subcarrier
%                 Mr_total = K * Nr (total receive antennas across all users)
%
%   Outputs:
%       W       - ZF precoding matrix, size (Mt x Mr_total)
%       scaling - Power scaling factor applied: sqrt(Mr_total / trace(W_raw * W_raw'))
%       g_eff   - Effective gain per stream: scaling * ones(Mr_total, 1)

    Mr_total = size(H_est, 1);
    Mt = size(H_est, 2);

    if Mt < Mr_total
        error('precoder_zf: Mt (%d) must be >= Mr_total (%d) for Zero-Forcing.', Mt, Mr_total);
    end

    % Right pseudo-inverse computed through economy QR of H':
    % H' = Q*R  =>  H*Q = R'  =>  W = Q/R'.
    % This avoids forming H*H' (normal equations), which squares the
    % condition number and is particularly fragile for square massive MIMO.
    [Q, R] = qr(H_est', 0);
    W_raw = Q / R';

    % Power normalization: trace(W * W') = Mr_total
    P_raw = sum(abs(W_raw(:)).^2);          % = trace(W_raw*W_raw'), em O(Mt*Mr)
    if P_raw > 0
        scaling = sqrt(Mr_total / P_raw);
    else
        scaling = 1;
    end
    W = W_raw * scaling;

    % Effective gain per stream for receiver equalization
    g_eff = scaling * ones(Mr_total, 1);
end

