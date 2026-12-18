function bits_hat = demodulate_symbols(yk, mode)
% DEMODULATE_SYMBOLS  Decisao rigida (distancia minima) para QPSK / 16-QAM Gray.
%
%   bits_hat = demodulate_symbols(yk, mode)
%
%   Inverso exato de modulate_bits (mesma ordem de bits).
%   QPSK  : b1 = Re<0 ; b2 = Im<0
%   16-QAM: b1 = Re<0 ; b2 = |Re|*sqrt(10) < 2 ; b3 = Im<0 ; b4 = |Im|*sqrt(10) < 2
%
%   Inputs:  yk   - simbolos recebidos (equalizados), coluna(s)
%            mode - 'QPSK' ou '16QAM'
%   Output:  bits_hat - bits detetados, coluna(s) com N*Nbs linhas

    switch mode
        case 'QPSK',  Nbs = 2;
        case '16QAM', Nbs = 4;
        otherwise
            error('demodulate_symbols: modo "%s" nao suportado (use QPSK ou 16QAM).', mode);
    end

    N = size(yk, 1);
    ncols = size(yk, 2);
    bits_hat = zeros(N*Nbs, ncols);
    for c = 1:ncols
        y = yk(:, c).';
        B = zeros(Nbs, N);
        if Nbs == 2
            B(1,:) = real(y) < 0;
            B(2,:) = imag(y) < 0;
        else
            s = sqrt(10);
            B(1,:) = real(y) < 0;
            B(2,:) = abs(real(y))*s < 2;
            B(3,:) = imag(y) < 0;
            B(4,:) = abs(imag(y))*s < 2;
        end
        bits_hat(:, c) = B(:);
    end
end
