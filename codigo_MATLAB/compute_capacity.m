function [C_sum, sinr_per_stream, C_wf, C_pa] = ...
    compute_capacity(H, W, U_users, sigma2_n, K, Nr)
% COMPUTE_CAPACITY
% Capacidade de soma MU-MIMO.
%
% C_sum: capacidade com interferencia residual tratada como ruido.
% C_wf : referencia cooperativa com water-filling.
% C_pa : referencia de alocacao de potencia nos streams.
%
% sigma2_n: variancia complexa do ruido por antena recetora.

[Mr,~,Nc] = size(H);
Nc_w = size(W,3);

if Mr ~= K*Nr
    error('Dimensoes de H inconsistentes.');
end

if size(W,2) ~= Mr
    error('Dimensoes de W inconsistentes.');
end

if sigma2_n <= 0
    error('sigma2_n tem de ser positivo.');
end

C_sum = 0;
C_wf = 0;
C_pa = 0;

sinr_acc = zeros(Mr,1);

for n = 1:Nc

    Hn = H(:,:,n);
    Wn = W(:,:,min(n,Nc_w));

    [P_sig,P_int,noise_factor] = ...
        stream_powers(Hn,Wn,U_users,K,Nr);

    % Ruido depois da combinacao
    noise_power = sigma2_n*noise_factor;

    % SINR por stream
    sinr = P_sig ./ (P_int + noise_power);

    % Capacidade atingivel
    C_sum = C_sum + sum(log2(1+sinr));

    sinr_acc = sinr_acc + sinr;

    % Limite cooperativo
    lambda = svd(Hn).^2;

    C_wf = C_wf + ...
        waterfill_capacity(lambda/sigma2_n,Mr);

    % Referencia de alocacao de potencia
    % (C_pa so tem significado para ZF/BD: feixes ortogonais, sem
    %  interferencia residual; para MMSE nao deve ser interpretado)
    colpow = sum(abs(Wn).^2,1).';

    gam = P_sig ./ max(colpow,eps) ./ noise_power;

    C_pa = C_pa + ...
        waterfill_capacity(gam,Mr);

end

C_sum = C_sum/Nc;
C_wf = C_wf/Nc;
C_pa = C_pa/Nc;

sinr_per_stream = sinr_acc/Nc;

end