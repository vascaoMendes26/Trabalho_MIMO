function x0 = crossing_point(x, y, target, use_log)
% CROSSING_POINT  Primeiro valor de x em que y desce abaixo de 'target'
%                 (interpolacao linear; em log10(y) se use_log = true).
%
%   x0 = crossing_point(x, y, target, use_log)
%
%   Serve para extrair "Eb/N0 necessario para BER = 1e-3" ou "Eb/N0 a partir
%   do qual o EVM cumpre o limiar 5G". Devolve NaN se y nunca desce abaixo de
%   target na gama simulada, e x(1) se ja comeca abaixo.
%   Pontos com y invalido (NaN) ou y<=0 (BER sem erros) em modo log sao tratados
%   como "abaixo" do alvo.

    if nargin < 4, use_log = false; end
    x = x(:); y = y(:);
    below = (y <= target) | (use_log & y <= 0);
    below(isnan(y)) = false;
    i = find(below, 1, 'first');
    if isempty(i), x0 = NaN; return; end
    if i == 1, x0 = x(1); return; end

    y1 = y(i-1); y2 = y(i);
    if use_log
        if y2 <= 0, y2 = target * 1e-3; end
        y1 = log10(y1); y2 = log10(y2); t = log10(target);
    else
        t = target;
    end
    if y1 == y2
        x0 = x(i);
    else
        x0 = x(i-1) + (t - y1) * (x(i) - x(i-1)) / (y2 - y1);
    end
end
