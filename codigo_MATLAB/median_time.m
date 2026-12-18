function t = median_time(f, reps)
% MEDIAN_TIME  Mediana (s) do tempo de 'reps' execucoes de f().
    ts = zeros(reps, 1);
    for i = 1:reps
        tic; f(); ts(i) = toc;
    end
    ts = sort(ts);
    t = ts(ceil(reps / 2));
end
