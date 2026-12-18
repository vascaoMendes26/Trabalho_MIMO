function xk = modulate_bits(bits, mode)
% MODULATE_BITS  Mapeia bits para simbolos QAM com mapeamento de Gray e Es = 1.
%
%   xk = modulate_bits(bits, mode)
%
%   Implementacao propria (nao depende da Communications Toolbox, corre em
%   MATLAB e em Octave).
%
%   QPSK  : bits (b1,b2)            -> ((1-2*b1) + j(1-2*b2)) / sqrt(2)
%   16-QAM: bits (b1,b2,b3,b4)      -> I = (1-2*b1)(3-2*b2)/sqrt(10)
%                                      Q = (1-2*b3)(3-2*b4)/sqrt(10)
%           (b1/b3 = sinal; b2/b4 = modulo => mapeamento de Gray por dimensao)
%
%   Energia media por simbolo: E|x|^2 = 1  (Es = 1).
%
%   Inputs:  bits - vetor coluna (ou matriz) de bits, comprimento multiplo de Nbs
%            mode - 'QPSK' ou '16QAM'
%   Output:  xk   - simbolos complexos, coluna(s) com N = numel(bits)/Nbs linhas

    switch mode
        case 'QPSK',  Nbs = 2;
        case '16QAM', Nbs = 4;
        otherwise
            error('modulate_bits: modo "%s" nao suportado (use QPSK ou 16QAM).', mode);
    end

    ncols = size(bits, 2);
    N     = size(bits, 1) / Nbs;
    if N ~= round(N)
        error('modulate_bits: numero de bits (%d) nao e multiplo de %d.', size(bits,1), Nbs);
    end

    xk = zeros(N, ncols);
    for c = 1:ncols
        b = reshape(double(bits(:, c)), Nbs, N);   % cada coluna = 1 simbolo
        if Nbs == 2
            xk(:, c) = ((1 - 2*b(1,:)) + 1j*(1 - 2*b(2,:))).' / sqrt(2);
        else
            I = (1 - 2*b(1,:)) .* (3 - 2*b(2,:));
            Q = (1 - 2*b(3,:)) .* (3 - 2*b(4,:));
            xk(:, c) = (I + 1j*Q).' / sqrt(10);
        end
    end
end
