function [evm_pct, err_energy, ref_energy] = compute_evm(x_ref, x_rx)
% COMPUTE_EVM  Error Vector Magnitude (EVM) em percentagem.
%
%   [evm_pct, err_energy, ref_energy] = compute_evm(x_ref, x_rx)
%
%   Definicao 3GPP (TS 38.104, Anexo B / TS 38.141): raiz da razao entre a
%   energia do vetor de erro e a energia do sinal de referencia, calculadas
%   sobre TODOS os simbolos medidos:
%
%       EVM(%) = 100 * sqrt( sum|x_rx - x_ref|^2 / sum|x_ref|^2 )
%
%   Para acumular EVM sobre varios slots NAO se deve fazer a media dos EVM
%   individuais (media das raizes != raiz da media; desigualdade de Jensen).
%   Por isso sao devolvidas tambem as energias parciais, para o chamador somar
%   err_energy e ref_energy e so no fim calcular a raiz.
%
%   Inputs:  x_ref - simbolos transmitidos (referencia)
%            x_rx  - simbolos recebidos e equalizados
%   Outputs: evm_pct, err_energy = sum|e|^2, ref_energy = sum|x_ref|^2

    e = x_rx(:) - x_ref(:);
    err_energy = sum(abs(e).^2);
    ref_energy = sum(abs(x_ref(:)).^2);
    evm_pct    = 100 * sqrt(err_energy / ref_energy);
end
