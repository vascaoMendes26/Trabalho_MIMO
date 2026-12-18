function T = evm_thresholds()
% EVM_THRESHOLDS  Limiares de EVM do 5G NR (3GPP TS 38.104, Tab. 6.5.2.2-1,
%                 BS tipo 1-C / 1-H, downlink; iguais em TS 38.101-1 para QPSK,
%                 16-QAM e 256-QAM no UE).
%
%   T.names  - nomes das modulacoes
%   T.values - limiar maximo de EVM (%) por modulacao
%   T.qpsk, T.qam16, T.qam64, T.qam256 - atalhos

    T.names  = {'QPSK', '16-QAM', '64-QAM', '256-QAM'};
    T.values = [17.5, 12.5, 8.0, 3.5];
    T.qpsk   = 17.5;
    T.qam16  = 12.5;
    T.qam64  = 8.0;
    T.qam256 = 3.5;
    T.source = '3GPP TS 38.104 Tab. 6.5.2.2-1';
end
