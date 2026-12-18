
function [C,p_alloc] = waterfill_capacity(gamma,P_tot)
% WATERFILL_CAPACITY
% Maximiza sum(log2(1+p_i*gamma_i))
% sujeito a sum(p_i)=P_tot e p_i>=0.

gamma = real(gamma(:));

if ~isscalar(P_tot) || ~isfinite(P_tot) || P_tot<0
    error('P_tot tem de ser um escalar finito >= 0.');
end

if any(~isfinite(gamma)) || any(gamma<0)
    error('gamma tem de conter valores finitos nao negativos.');
end

p_alloc = zeros(size(gamma));
C = 0;

if P_tot==0
    return;
end

valid = find(gamma>1e-12);

if isempty(valid)
    return;
end

[g,ord] = sort(gamma(valid),'descend');

N = numel(g);
invg = 1./g;
cs = cumsum(invg);

mu_n = (P_tot+cs)./(1:N).';

% O conjunto ativo e um prefixo dos canais ordenados.
ok = mu_n>invg;

n = find(ok,1,'last');

if isempty(n)
    return;
end

mu = mu_n(n);

p_sorted = zeros(N,1);
p_sorted(1:n) = max(mu-invg(1:n),0);

C = sum(log2(1+p_sorted.*g));

p_alloc(valid(ord)) = p_sorted;
end
