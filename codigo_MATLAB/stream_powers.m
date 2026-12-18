
function [P_sig,P_int,noise_factor] = ...
    stream_powers(Hn,W,U_users,K,Nr)
% STREAM_POWERS
% Calcula potencia desejada, interferencia e fator de ruido
% depois dos combinadores dos utilizadores.

Mr = K*Nr;

if size(Hn,1) ~= Mr || size(W,2) ~= Mr
    error('Dimensoes inconsistentes em stream_powers.');
end

if isempty(U_users)
    G = Hn*W;
    noise_factor = ones(Mr,1);
else
    G = zeros(Mr,Mr);
    noise_factor = zeros(Mr,1);

    for k = 1:K
        idx = (k-1)*Nr+(1:Nr);
        Uk = U_users{k};

        if size(Uk,1) ~= Nr
            error('Combinador do utilizador %d tem dimensao incorreta.',k);
        end

        ns = size(Uk,2);

        if ns > Nr
            error('Numero de streams do utilizador %d invalido.',k);
        end

        out_idx = idx(1:ns);

        G(out_idx,:) = Uk'*Hn(idx,:)*W;

        % Cada coluna de Uk corresponde a um output combinado.
        noise_factor(out_idx) = sum(abs(Uk).^2,1).';
    end
end

A = abs(G).^2;

P_sig = real(diag(A));
P_int = real(sum(A,2)-P_sig);

% Protecao contra pequenos valores negativos de arredondamento.
P_sig = max(P_sig,0);
P_int = max(P_int,0);

noise_factor = max(real(noise_factor),0);
end
