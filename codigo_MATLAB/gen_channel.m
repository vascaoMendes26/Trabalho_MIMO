
function H = gen_channel(Mt, K, Nr, Nc, channel_type)
% GEN_CHANNEL
% Gera o canal MU-MIMO.
%
% H: (K*Nr x Mt x Nc)
%
% RAYL: canal Rayleigh i.i.d. CN(0,1)
% AWGN/PHASE: coeficientes com magnitude unitaria e fase aleatoria.
%
% NOTA:
% O segundo modelo corresponde a fading apenas de fase,
% nao a um canal AWGN convencional.

if any([Mt K Nr Nc] <= 0) || ...
        any(mod([Mt K Nr Nc],1) ~= 0)

    error('gen_channel: dimensoes invalidas.');

end

Mr_total = K * Nr;

switch upper(channel_type)

    case 'RAYL'

        H = (randn(Mr_total,Mt,Nc) + ...
            1j*randn(Mr_total,Mt,Nc))/sqrt(2);

    case {'AWGN','PHASE'}

        H = exp(1j*2*pi*rand(Mr_total,Mt,Nc));

    otherwise

        error('Tipo de canal desconhecido: %s',channel_type);

end

end
