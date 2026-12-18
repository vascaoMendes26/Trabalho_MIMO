function ber = theory_ber(mode, channel, EbN0_dB, L)
% THEORY_BER  BER teorica (Gray, decisao rigida) para QPSK e 16-QAM.
%
%   ber = theory_ber(mode, channel, EbN0_dB, L)
%
%   mode    : 'QPSK' | '16QAM'
%   channel : 'AWGN' | 'RAYL'
%   EbN0_dB : vetor de Eb/N0 medio por ramo (dB)
%   L       : ordem de diversidade (nº de ramos MRC / ganho |h|^2 ~ Gamma(L,1)).
%             L = 1 (omissao) = SISO.  Para MRT com L antenas e 1 utilizador
%             a SNR por simbolo e ||h||^2 * Es/N0, com ||h||^2 ~ Gamma(L,1).
%
%   QPSK (Haykin, Proakis cap. 14):
%       AWGN : Pb = Q( sqrt(2 Eb/N0) )
%       Rayl.: Pb = [(1-mu)/2]^L * sum_{k=0}^{L-1} C(L-1+k,k) [(1+mu)/2]^k,
%              mu = sqrt( g/(1+g) ),   g = Eb/N0
%
%   16-QAM (Es = 1, a^2 = 1/10, Gray; MSB = sinal, LSB = modulo, por dimensao).
%   Com Q_i = Q(i*a/sigma_d) e (a/sigma_d)^2 = 0.8*Eb/N0:
%       Pb = (3/4) Q_1 + (1/2) Q_3 - (1/4) Q_5      (exata para decisao por dimensao)
%   Em Rayleigh, cada termo Q(sqrt(c^2 x gamma)) e mediado sobre x ~ Gamma(L,1)
%   com a mesma formula fechada do QPSK, usando  g_i = i^2 * 0.4 * Eb/N0.

    if nargin < 4 || isempty(L), L = 1; end
    g = 10 .^ (EbN0_dB(:) / 10);

    switch mode
        case 'QPSK'
            if strcmp(channel, 'AWGN')
                ber = qfun_local(sqrt(2 * g));
            else
                ber = rayl_avg(g, L);
            end
        case '16QAM'
            if strcmp(channel, 'AWGN')
                ber = 0.75*qfun_local(sqrt(0.8*g)) + 0.5*qfun_local(sqrt(9*0.8*g)) ...
                    - 0.25*qfun_local(sqrt(25*0.8*g));
            else
                ber = 0.75*rayl_avg(0.4*g, L) + 0.5*rayl_avg(9*0.4*g, L) ...
                    - 0.25*rayl_avg(25*0.4*g, L);
            end
        otherwise
            error('theory_ber: modo "%s" nao suportado.', mode);
    end
    ber = reshape(ber, size(EbN0_dB));
end

function q = qfun_local(x)
    q = 0.5 * erfc(x / sqrt(2));
end

function p = rayl_avg(g, L)
% E[ Q( sqrt(2 g x) ) ],  x ~ Gamma(L,1)  (fechada, Proakis eq. 14.4-15)
    mu = sqrt(g ./ (1 + g));
    p = zeros(size(g));
    for k = 0:L-1
        p = p + nchoosek(L-1+k, k) * ((1+mu)/2).^k;
    end
    p = ((1-mu)/2).^L .* p;
end
