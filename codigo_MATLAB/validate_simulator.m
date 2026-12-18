function all_ok = validate_simulator(full_run)
% VALIDATE_SIMULATOR  Validacao do simulador contra teoria fechada.
%
%   all_ok = validate_simulator()        % validacao completa (~1-3 min)
%   all_ok = validate_simulator(false)   % so testes algebricos (segundos)
%
%   Bloco A - Algebra dos precodificadores e da capacidade
%     * ZF anula a interferencia, potencia = Mr_total, ganho g_eff = beta
%     * BD (SVD multiutilizador) anula interferencia entre utilizadores, 1b e
%       (Mt=64,K=8,Nr=8); ramo Mt>Mr_total (QR completo)
%     * MMSE -> ZF quando sigma^2 -> 0
%     * C_ZF = Mr*log2(1+beta^2/sigma^2) (forma fechada) e
%       C_igual <= C_water-filling <= limite cooperativo
%     * water-filling: soma das potencias = P_tot; caso conhecido
%   Bloco B - Monte Carlo do motor completo vs teoria (z-score |z| < 4)
%     * SISO AWGN/Rayleigh QPSK e 16-QAM  (Q-function e formula fechada)
%     * MRT 4x1 em Rayleigh (diversidade L = 4)
%     * EVM em AWGN = sqrt(N0/Es);  capacidade ergodica SISO Rayleigh = e^{1/g} E1(1/g)/ln 2
%
%   Todos os testes imprimem PASS/FAIL; a funcao devolve true se todos passam.

    if nargin < 1, full_run = true; end
    T = {};      % {nome, passou, detalhe}
    rng_local(7);

    %% ---------------- Bloco A: algebra ----------------
    fprintf('--- Bloco A: algebra dos precodificadores e capacidade ---\n');

    % Modulacao
    for md = {'QPSK', '16QAM'}
        Nbs = 2 + 2*strcmp(md{1}, '16QAM');
        b = randi([0 1], Nbs * 20000, 1);
        x = modulate_bits(b, md{1});
        T = add(T, ['Modem ' md{1} ': ida-e-volta sem erros'], isequal(demodulate_symbols(x, md{1}), b), '');
        T = add(T, ['Modem ' md{1} ': Es = 1'], abs(mean(abs(x).^2) - 1) < 0.02, sprintf('Es=%.4f', mean(abs(x).^2)));
    end
    % Gray 16-QAM: vizinhos mais proximos diferem num so bit
    pts = zeros(16, 1); bb = zeros(16, 4);
    for v = 0:15
        bits4 = [bitand(v,8)>0 bitand(v,4)>0 bitand(v,2)>0 bitand(v,1)>0]';
        bb(v+1, :) = bits4'; pts(v+1) = modulate_bits(bits4, '16QAM');
    end
    dmat = abs(repmat(pts, 1, 16) - repmat(pts.', 16, 1)) + 1e3*eye(16);
    dmin = min(dmat(:));
    viol = 0;
    for a = 1:16
        for c = a+1:16
            if abs(abs(pts(a) - pts(c)) - dmin) < 1e-9 && sum(bb(a,:) ~= bb(c,:)) ~= 1, viol = viol + 1; end
        end
    end
    T = add(T, 'Modem 16-QAM: mapeamento de Gray', viol == 0, sprintf('%d violacoes', viol));

    % ZF
    for cfgs = {[16 16 1], [16 4 1], [64 8 1]}
        c = cfgs{1}; Mt = c(1); K = c(2); Nr = c(3); Mr = K*Nr;
        H = cn(Mr, Mt);
        [W, sc, g] = precoder_zf(H);
        Ge = H*W;
        T = add(T, sprintf('ZF %dx%d: interferencia nula', Mr, Mt), norm(Ge - diag(diag(Ge)), 'fro') < 1e-8, '');
        T = add(T, sprintf('ZF %dx%d: trace(WW'') = Mr', Mr, Mt), abs(trace(W*W') - Mr) < 1e-9, '');
        T = add(T, sprintf('ZF %dx%d: g_eff = H*W (diagonal)', Mr, Mt), norm(real(diag(Ge)) - g) < 1e-9, '');
    end

    % BD
    bd_cases = {[16 16 1], [16 2 8], [64 8 8], [24 2 8], [20 5 1]};   % os 2 ultimos: Mt > Mr_total
    for q = 1:numel(bd_cases)
        c = bd_cases{q}; Mt = c(1); K = c(2); Nr = c(3); Mr = K*Nr;
        H = cn(Mr, Mt);
        [W, U, ~, g] = precoder_svd(H, K, Nr);
        [Ps, Pi] = stream_powers(H, W, U, K, Nr);
        T = add(T, sprintf('BD Mt=%d K=%d Nr=%d: interferencia nula', Mt, K, Nr), max(Pi) < 1e-12, sprintf('max P_int=%.1e', max(Pi)));
        T = add(T, sprintf('BD Mt=%d K=%d Nr=%d: trace(WW'') = Mr', Mt, K, Nr), abs(trace(W*W') - Mr) < 1e-8, '');
        T = add(T, sprintf('BD Mt=%d K=%d Nr=%d: g_eff = |ganho efetivo|', Mt, K, Nr), norm(sqrt(Ps) - abs(g(:))) < 1e-8 * max(1, norm(sqrt(Ps))), '');
    end

    % MMSE -> ZF
    H = cn(16, 16);
    [Wm, ~, ~] = precoder_mmse(H, 1e-12);
    Wz = precoder_zf(H);
    T = add(T, 'MMSE (sigma^2 -> 0) = ZF', norm(Wm - Wz, 'fro') / norm(Wz, 'fro') < 1e-6, '');
    [Wm, ~, gm] = precoder_mmse(H, 0.05);
    T = add(T, 'MMSE: trace(WW'') = Mr', abs(trace(Wm*Wm') - 16) < 1e-9, '');

    % Capacidade
    sn2 = 0.05; Mr = 16;
    H = cn(Mr, Mr); [W, ~, g] = precoder_zf(H);
    [Cz, ~, Cwf, Cpa] = compute_capacity(H, W, [], sn2, Mr, 1);
    beta2 = Mr / real(trace((H*H') \ eye(Mr)));
    T = add(T, 'C_ZF = Mr*log2(1+beta^2/sigma^2) (forma fechada)', abs(Cz - Mr*log2(1 + beta2/sn2)) < 1e-8, sprintf('%.4f vs %.4f', Cz, Mr*log2(1+beta2/sn2)));
    T = add(T, 'C_ZF <= C_WF-streams <= limite cooperativo', Cz <= Cpa + 1e-9 && Cpa <= Cwf + 1e-9, sprintf('%.2f <= %.2f <= %.2f', Cz, Cpa, Cwf));

    [Cw, pw] = waterfill_capacity([5 2 0.4 0.05], 3);
    T = add(T, 'Water-filling: soma das potencias = P_tot', abs(sum(pw) - 3) < 1e-10, '');
    T = add(T, 'Water-filling: caso conhecido (mu = 3.1 ... )', abs(Cw - (log2(1+1.65*5)+log2(1+1.35*2))) < 1e-9, sprintf('C=%.4f', Cw));

    % EVM e crossing_point
    xr = modulate_bits(randi([0 1], 2000, 1), 'QPSK'); ev = compute_evm(xr, xr*1.1);
    T = add(T, 'EVM de x*1.1 = 10 %', abs(ev - 10) < 1e-9, sprintf('%.6f', ev));
    T = add(T, 'crossing_point (interpolacao)', abs(crossing_point([0 10], [1e-1 1e-3], 1e-2, true) - 5) < 1e-9, '');

    % BER teorica em pontos conhecidos
    T = add(T, 'theory_ber QPSK AWGN @ 9.59 dB ~ 1e-5', abs(log10(theory_ber('QPSK', 'AWGN', 9.59, 1)) + 5) < 0.02, '');
    T = add(T, 'theory_ber QPSK Rayleigh @ 20 dB = 1/(4g)', abs(theory_ber('QPSK', 'RAYL', 40, 1) * 4e4 - 1) < 1e-3, '');

    %% ---------------- Bloco B: Monte Carlo vs teoria ----------------
    if full_run
        fprintf('--- Bloco B: Monte Carlo do motor completo vs teoria ---\n');
        cases = {
            % Mt K Nr  mode    chan   EbN0  L   (L = ordem de diversidade teorica)
            1  1  1  'QPSK'  'AWGN' 6   1
            1  1  1  'QPSK'  'RAYL' 10  1
            1  1  1  '16QAM' 'AWGN' 10  1
            1  1  1  '16QAM' 'RAYL' 15  1
            4  1  1  'QPSK'  'RAYL' 6   4
            4  1  1  '16QAM' 'RAYL' 8   4 };
        for i = 1:size(cases, 1)
            Mt = cases{i,1}; K = cases{i,2}; Nr = cases{i,3};
            md = cases{i,4}; ch = cases{i,5}; eb = cases{i,6}; L = cases{i,7};
            cfg = struct('Mt', Mt, 'K', K, 'Nr', Nr, 'Nc', 1, 'mode', md, 'precoder', 'ZF', ...
                'channel_type', ch, 'EbN0_dB', eb, 'NSlot', 150000, 'chan_err_var', 0, ...
                'target_errors', 2000, 'min_slots', 100, 'seed', 11, 'compute_wf', false, ...
                'label', sprintf('val %s %s', md, ch));
            r = run_simulation(cfg);
            th = theory_ber(md, ch, eb, L);
            z = (r.BER - th) / sqrt(th * (1 - th) / r.Nbits);
            T = add(T, sprintf('BER %dx%d %s %s @%gdB: sim=%.3e teoria=%.3e', Mt, K, md, ch, eb, r.BER, th), abs(z) < 4, sprintf('z=%.2f, erros=%d', z, r.Nerr));
        end

        % EVM em AWGN (SISO): EVM_rms = 100*sqrt(N0/Es)
        cfg = struct('Mt', 1, 'K', 1, 'Nr', 1, 'Nc', 1, 'mode', 'QPSK', 'precoder', 'ZF', ...
            'channel_type', 'AWGN', 'EbN0_dB', 10, 'NSlot', 40000, 'chan_err_var', 0, 'seed', 5, ...
            'compute_wf', false, 'label', 'val EVM');
        r = run_simulation(cfg);
        evm_th = 100 * sqrt(1 / (2 * 10));
        T = add(T, sprintf('EVM AWGN QPSK @10dB: sim=%.2f%% teoria=%.2f%%', r.EVM_rms, evm_th), abs(r.EVM_rms - evm_th) / evm_th < 0.02, '');

        % Capacidade ergodica SISO Rayleigh
        sn = 1 / (2 * 10^(1.0));            % Eb/N0 = 10 dB, QPSK
        gam = 1 / sn;
        c_th = exp(1/gam) * expint(1/gam) / log(2);
        cfg = struct('Mt', 1, 'K', 1, 'Nr', 1, 'Nc', 1, 'mode', 'QPSK', 'precoder', 'ZF', ...
            'channel_type', 'RAYL', 'EbN0_dB', 10, 'NSlot', 100000, 'chan_err_var', 0, 'seed', 5, ...
            'compute_wf', true, 'label', 'val cap');
        r = run_simulation(cfg);
        T = add(T, sprintf('Capacidade ergodica SISO Rayleigh @10dB: sim=%.4f teoria=%.4f', r.Capacity, c_th), ...
            abs(r.Capacity - c_th) < 3 * r.Capacity_CI / 1.96 + 1e-3, sprintf('IC95=+-%.4f', r.Capacity_CI));
        T = add(T, 'Limite cooperativo SISO = capacidade SISO', abs(r.Capacity_WF - r.Capacity) < 3 * r.Capacity_CI / 1.96 + 1e-3, '');
    end

    %% ---------------- Resumo ----------------
    npass = 0;
    for i = 1:size(T, 1)
        if T{i,2}, tag = 'PASS'; npass = npass + 1; else, tag = 'FAIL'; end
        fprintf('[%s] %s %s\n', tag, T{i,1}, T{i,3});
    end
    all_ok = (npass == size(T, 1));
    fprintf('\n%d/%d testes passaram.\n', npass, size(T, 1));
end

function T = add(T, name, ok, detail)
    T(end+1, :) = {name, logical(ok), detail};
end

function H = cn(m, n)
    H = (randn(m, n) + 1j * randn(m, n)) / sqrt(2);
end

function rng_local(seed)
    try
        rng(seed, 'twister');
    catch
        rand('twister', seed); randn('state', seed); %#ok<RAND>
    end
end
