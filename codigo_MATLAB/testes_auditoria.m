% TESTES_AUDITORIA  Verificacoes rapidas (segundos) da auditoria matematica.
%   Correr na pasta software_sm:  >> testes_auditoria
%   Nao e uma simulacao de BER: usa 1 canal 16x16 e 1 canal 512x512.

rng(1);
H  = (randn(16) + 1j*randn(16)) / sqrt(2);
s2 = 0.1;

% T1 - ZF/MMSE nao dependem do agrupamento das antenas por utilizador
[Wz, ~, ~] = precoder_zf(H);
[Wm, ~, ~] = precoder_mmse(H, s2);
[Pa, Ia] = stream_powers(H, Wz, [], 16, 1);
[Pb, Ib] = stream_powers(H, Wz, [], 2, 8);
fprintf('T1  ZF   (K=16,Nr=1) vs (K=2,Nr=8): %g  (esperado 0)\n', max(abs([Pa - Pb; Ia - Ib])));
[Pa, Ia] = stream_powers(H, Wm, [], 16, 1);
[Pb, Ib] = stream_powers(H, Wm, [], 2, 8);
fprintf('T1  MMSE (K=16,Nr=1) vs (K=2,Nr=8): %g  (esperado 0)\n', max(abs([Pa - Pb; Ia - Ib])));

% T2 - ZF+WF e BD+WF tem os mesmos ganhos por unidade de potencia (Nr=1, quadrado)
[Ws, ~, ~, ~] = precoder_svd(H, 16, 1);
gz = stream_powers(H, Wz, [], 16, 1) ./ sum(abs(Wz).^2, 1).';
gs = stream_powers(H, Ws, [], 16, 1) ./ sum(abs(Ws).^2, 1).';
fprintf('T2  ZF+WF vs BD+WF: %g  (esperado ~1e-12)\n', max(abs(gz - gs) ./ gz));

% T3 - limites do RZF/MMSE
W0 = precoder_mmse(H, 1e-12);
fprintf('T3a RZF (alpha->0)   -> ZF : %g  (esperado ~0)\n', norm(W0 - Wz, 'fro') / norm(Wz, 'fro'));
Wi   = precoder_mmse(H, 1e8);
Wmrt = H' * sqrt(16 / norm(H, 'fro')^2);
fprintf('T3b RZF (alpha->inf) -> MRT: %g  (esperado ~0)\n', norm(Wi - Wmrt, 'fro') / norm(Wmrt, 'fro'));

% T4 - SINR do MMSE 512x512 vs formula de sistema grande (K = M)
M  = 512;
Hm = (randn(M) + 1j*randn(M)) / sqrt(2);
EsN0_list = [-1 5 11];
for t = 1:numel(EsN0_list)
    s2 = 10^(-EsN0_list(t) / 10);
    Wm = precoder_mmse(Hm, s2);
    [P, I] = stream_powers(Hm, Wm, [], M, 1);
    s = M / s2;
    fprintf('T4  Es/N0 = %3d dB: SINR simulada %.1f dB | teoria %.1f dB\n', EsN0_list(t), ...
        10*log10(median(P ./ (I + s2))), 10*log10((-1 + sqrt(1 + 4*s)) / 2));
end

% T5 - limite do ZF quadrado: beta^2 <= Mr * lambda_min
[~, ~, gzm] = precoder_zf(Hm);
fprintf('T5  beta^2 <= Mr*lambda_min: %d  (esperado 1)\n', gzm(1)^2 <= M * min(eig(Hm * Hm')) + 1e-9);