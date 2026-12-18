
function H_est = add_channel_error(H,variance)
% ADD_CHANNEL_ERROR
% H_est = H + E, E ~ CN(0,variance) elemento a elemento.

if ~isscalar(variance) || ~isfinite(variance) || variance<0
    error('variance tem de ser um escalar finito >= 0.');
end

if variance==0
    H_est = H;
    return;
end

[Mr,Mt,Nc] = size(H);

E = sqrt(variance/2)* ...
    (randn(Mr,Mt,Nc)+1j*randn(Mr,Mt,Nc));

H_est = H+E;
end
