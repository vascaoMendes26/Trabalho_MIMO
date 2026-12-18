
function [W, scaling, g_eff] = precoder_mmse(H_est, sigma2_n)
% PRECODER_MMSE - Regularized Zero Forcing / MMSE precoding.
% Potencia total: trace(W*W') = Mr.
%
% Com Ptot=Mr e Es=1 por stream:
% alpha = Mr*sigma2_n/Ptot = sigma2_n.

[Mr,Mt] = size(H_est);

if Mt < Mr
    error('MMSE requer Mt >= Mr.');
end

if ~isscalar(sigma2_n) || sigma2_n < 0
    error('sigma2_n tem de ser um escalar >= 0.');
end

alpha = sigma2_n;

A = H_est*H_est' + alpha*eye(Mr);

% Evita a inversao explicita.
W_raw = H_est'/A;

P_raw = sum(abs(W_raw(:)).^2);

if ~isfinite(P_raw) || P_raw <= eps
    error('MMSE: potencia do precodificador invalida.');
end

scaling = sqrt(Mr/P_raw);
W = scaling*W_raw;

% O MMSE nao elimina toda a interferencia.
% g_eff e apenas o ganho diagonal para equalizacao 1-tap.
g_eff = diag(H_est*W);
end
