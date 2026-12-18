%% ========================================================================
%  QUICK TEST - verificacao rapida (< 1 min) de que todos os modulos correm.
%  Para a validacao contra a teoria use:  validate_simulator
% =========================================================================
clear; clc; close all;
fprintf('=== QUICK TEST ===\n\n');

fprintf('1) gen_channel / add_channel_error ... ');
H1 = gen_channel(16, 16, 1, 1, 'RAYL');
H2 = gen_channel(16, 2, 8, 1, 'RAYL');
assert(isequal(size(H1), [16 16]) && isequal(size(H2), [16 16]));
assert(isequal(add_channel_error(H1, 0), H1));
assert(~isequal(add_channel_error(H1, 0.05), H1));
fprintf('OK\n');

fprintf('2) modulate_bits / demodulate_symbols ... ');
for md = {'QPSK', '16QAM'}
    nb = 2 + 2*strcmp(md{1}, '16QAM');
    b = randi([0 1], nb*64, 1);
    assert(isequal(demodulate_symbols(modulate_bits(b, md{1}), md{1}), b));
end
fprintf('OK\n');

fprintf('3) precoder_zf / precoder_svd / precoder_mmse ... ');
[Wz, ~, ~] = precoder_zf(H1);
assert(abs(trace(Wz*Wz') - 16) < 1e-9 && norm(H1*Wz - diag(diag(H1*Wz)), 'fro') < 1e-8);
[Ws, Us, ~, ~] = precoder_svd(H2, 2, 8);
[~, Pi] = stream_powers(H2, Ws, Us, 2, 8);
assert(abs(trace(Ws*Ws') - 16) < 1e-9 && max(Pi) < 1e-12);
[Wm, ~, ~] = precoder_mmse(H1, 0.05);
assert(abs(trace(Wm*Wm') - 16) < 1e-9);
fprintf('OK\n');

fprintf('4) Fast BD 512x512 (K=64, Nr=8) ... ');
Hb = (randn(512, 512) + 1j*randn(512, 512)) / sqrt(2);
tic; [Wb, Ub, ~, ~] = precoder_svd(Hb, 64, 8); tb = toc;
[~, Pi] = stream_powers(Hb, Wb, Ub, 64, 8);
assert(abs(trace(Wb*Wb') - 512) < 1e-6 && max(Pi) < 1e-10);
fprintf('BD OK (%.2f s); ZF 512x512 ... ', tb);
[Wbz, ~, ~] = precoder_zf(Hb);
assert(abs(trace(Wbz*Wbz') - 512) < 1e-5 && all(isfinite(Wbz(:))));
fprintf('OK\n');

fprintf('5) compute_capacity ... ');
[C, ~, Cwf, Cpa] = compute_capacity(H1, Wz, [], 0.05, 16, 1);
assert(C > 0 && C <= Cpa + 1e-9 && Cpa <= Cwf + 1e-9);
fprintf('OK (ZF=%.1f, ZF+WF=%.1f, coop=%.1f bits/s/Hz)\n', C, Cpa, Cwf);

fprintf('6) run_simulation (todas as tecnicas, Nc = 1 e 4, AWGN e Rayleigh) ...\n');
base = struct('Mt', 16, 'K', 16, 'Nr', 1, 'Nc', 1, 'mode', 'QPSK', 'precoder', 'ZF', ...
    'channel_type', 'RAYL', 'EbN0_dB', [0 10 20], 'NSlot', 40, 'chan_err_var', 0, ...
    'seed', 1, 'label', 'qt');
for pr = {'ZF', 'SVD', 'MMSE'}
    for md = {'QPSK', '16QAM'}
        cfg = base; cfg.precoder = pr{1}; cfg.mode = md{1}; cfg.label = [pr{1} ' ' md{1}];
        r = run_simulation(cfg);
        assert(numel(r.BER) == numel(cfg.EbN0_dB) && all(isfinite(r.BER)));
        assert(all(r.BER >= 0 & r.BER <= 1) && all(isfinite(r.EVM)));
        fprintf('   %-12s BER = [%.2e %.2e %.2e]  EVM = [%.1f %.1f %.1f]%%\n', cfg.label, r.BER, r.EVM);
    end
end
cfg = base; cfg.Nc = 4; cfg.label = 'Nc=4'; r = run_simulation(cfg);
cfg = base; cfg.channel_type = 'AWGN'; cfg.label = 'AWGN'; r = run_simulation(cfg);
cfg = base; cfg.Mt = 16; cfg.K = 2; cfg.Nr = 8; cfg.precoder = 'SVD'; cfg.chan_err_var = 0.05; cfg.label = 'BD 1b erro'; r = run_simulation(cfg);
assert(r.SIR_dB(1) < 60);
fprintf('OK\n\n=== QUICK TEST CONCLUIDO ===\n');
