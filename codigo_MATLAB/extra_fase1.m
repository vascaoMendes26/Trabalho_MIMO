function extra_fase1(quick)
% EXTRA_FASE1  Analises adicionais da Fase 1 (CSI perfeita).
%
%   extra_fase1          % estatistica completa (~10-15 min no MATLAB Online)
%   extra_fase1(true)    % ensaio rapido (~1-2 min), so para ver se corre
%   extra_fase1(2)       % estatistica longa para o PC fixo (~2-3 h)
%
%   Usa apenas as funcoes do simulador (gen_channel, precoder_*, stream_powers,
%   run_simulation, theory_ber, waterfill_capacity, modulate_bits,
%   demodulate_symbols). Grava em figures/:
%
%   Extra_A_valores_proprios.png  - CDF de Mt*lambda_min(HH^H) vs Exp(1) e CDF do
%                                   numero de condicao kappa(H) (apontamentos SVD;
%                                   Peel et al. 2005, Sec. III-B).
%   Extra_B_antenas_excesso.png   - K = 16 fixo, Mt = 16...32: a diversidade do BD
%                                   passa a Mt-K+1 (teoria exata Gamma(Mt-K+1));
%                                   ZF e MMSE para comparacao; capacidade vs Mt.
%   Extra_C_regularizacao_MMSE.png- varrimento alpha = c*sigma^2 no cenario 1a:
%                                   otimo em c ~ 1 (rho_opt = K sigma^2, Peel Sec. IV),
%                                   c -> 0 tende para ZF, c -> inf para MRT.
%   Extra_D_soma_taxas_Tenenbaum.png - taxa de soma com detecao escalar vs conjunta
%                                   (Tenenbaum & Adve 2009, eqs. (3) e (10)), limite
%                                   DPC (sum-power iterative water-filling, Jindal et
%                                   al. 2005, ref. [7] do artigo) e limite cooperativo.
%                                   Configuracao K=2, M=4, Nk=2 (Fig. 2 do artigo) e
%                                   cenario 1b (K=2, Mt=16, Nr=8).
%   Extra_E_MMSE_teoria_2a.png    - BER do cenario 2a (de Fase1_results.mat) com a
%                                   previsao de sistema grande do MMSE e a teoria
%                                   SISO Rayleigh exata do BD (Nr = 1, Mt = K).

    if nargin < 1 || isempty(quick), quick = 0; end
    nivel = double(quick);        % 0 = normal | 1 (true) = rapido | 2 = longo (PC fixo)
    longo = (nivel == 2);
    quick = (nivel == 1);
    this_dir = fileparts(mfilename('fullpath'));
    if isempty(this_dir), this_dir = pwd; end
    fig_dir = fullfile(this_dir, 'figures');
    if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end
    set_seed(2026);
    t_all = tic;
    R = struct();

    fprintf('\n=== EXTRA FASE 1 %s%s===\n', ternary(quick, '[MODO RAPIDO] ', ''), ternary(longo, '[MODO LONGO] ', ''));

    %% ---------------- A) valores proprios e numero de condicao ----------------
    fprintf('A) valores proprios / numero de condicao ...\n');
    if quick, nrep = [2000 20]; elseif longo, nrep = [200000 2000]; else, nrep = [20000 300]; end
    Ms = [16 512];
    xs = cell(1, 2);
    for m = 1:2
        M = Ms(m);
        v = zeros(nrep(m), 1);
        for r = 1:nrep(m)
            H = gen_channel(M, M, 1, 1, 'RAYL');
            v(r) = M * min(real(eig(H * H')));
        end
        xs{m} = sort(max(v, 1e-12));
    end
    kap_cfg = [16 16; 32 16; 512 512];          % [Mt K]
    if quick, nk = [2000 2000 10]; elseif longo, nk = [200000 200000 1000]; else, nk = [20000 20000 200]; end
    kap = cell(1, 3);
    for c = 1:3
        v = zeros(nk(c), 1);
        for r = 1:nk(c)
            H = gen_channel(kap_cfg(c, 1), kap_cfg(c, 2), 1, 1, 'RAYL');
            s = svd(H);
            v(r) = 20 * log10(s(1) / s(end));
        end
        kap{c} = sort(v);
    end
    R.A.Ms = Ms; R.A.Mlambda = xs; R.A.kappa_cfg = kap_cfg; R.A.kappa_dB = kap;

    f = new_fig('Extra A', 16, 7);
    ax = subplot(1, 2, 1); hold(ax, 'on');
    xx = logspace(-3, 1, 200);
    loglog(ax, xx, 1 - exp(-xx), 'k-', 'LineWidth', 1.4);
    cols = [0 0.447 0.741; 0.85 0.325 0.098];
    for m = 1:2
        n = numel(xs{m});
        loglog(ax, xs{m}, (1:n).' / n, 'o', 'Color', cols(m, :), 'MarkerSize', 3);
    end
    set(ax, 'XScale', 'log', 'YScale', 'log'); xlim(ax, [1e-3 10]); ylim(ax, [1e-3 1]);
    xlabel(ax, 'x'); ylabel(ax, 'P(M_t \lambda_{min} \leq x)');
    title(ax, 'M_t\lambda_{min}(HH^H), M_t = K');
    legend(ax, {'Exp(1) (teoria)', '16\times16', '512\times512'}, 'Location', 'southeast');
    style_ax(ax);
    ax = subplot(1, 2, 2); hold(ax, 'on');
    labs = {'16\times16 (M_t = K)', '32\times16 (M_t = 2K)', '512\times512 (M_t = K)'};
    cols3 = [0 0.447 0.741; 0.466 0.674 0.188; 0.85 0.325 0.098];
    for c = 1:3
        n = numel(kap{c});
        plot(ax, kap{c}, (1:n).' / n, '-', 'Color', cols3(c, :), 'LineWidth', 1.5);
    end
    xlabel(ax, '\kappa(H) = \sigma_{max}/\sigma_{min} (dB)'); ylabel(ax, 'CDF');
    title(ax, 'Numero de condicao'); legend(ax, labs, 'Location', 'southeast');
    style_ax(ax);
    save_fig(f, fullfile(fig_dir, 'Extra_A_valores_proprios.png'));
    fprintf('   mediana de Mt*lambda_min: 16x16 = %.3f | 512x512 = %.3f (Exp(1): %.3f)\n', ...
        median(xs{1}), median(xs{2}), log(2));
    fprintf('   mediana de kappa (dB): 16x16 = %.1f | 32x16 = %.1f | 512x512 = %.1f\n', ...
        median(kap{1}), median(kap{2}), median(kap{3}));

    %% ---------------- B) antenas em excesso ----------------
    fprintf('B) antenas em excesso (K = 16, Nr = 1) ...\n');
    K = 16;
    Mt_list = [16 17 18 20 24 32];
    if quick
        EbB = -4:4:28; NS = 300; mins = 20;
    elseif longo
        EbB = -4:2:40; NS = 40000; mins = 500;
    else
        EbB = -4:2:30; NS = 6000; mins = 200;
    end
    precB = {'SVD', 'ZF', 'MMSE'};
    resB = cell(numel(Mt_list), numel(precB));
    for im = 1:numel(Mt_list)
        for ip = 1:numel(precB)
            cfg = struct('Mt', Mt_list(im), 'K', K, 'Nr', 1, 'Nc', 1, 'mode', 'QPSK', ...
                'precoder', precB{ip}, 'channel_type', 'RAYL', 'EbN0_dB', EbB, ...
                'NSlot', NS, 'chan_err_var', 0, 'target_errors', 300, 'min_slots', mins, ...
                'seed', 2026 + im, 'compute_wf', false, ...
                'label', sprintf('Mt=%d %s', Mt_list(im), precB{ip}));
            resB{im, ip} = run_simulation(cfg);
        end
    end
    R.B.Mt = Mt_list; R.B.K = K; R.B.EbN0_dB = EbB; R.B.prec = precB; R.B.res = resB;

    f = new_fig('Extra B', 16, 7.5);
    ax = subplot(1, 2, 1); hold(ax, 'on');
    cmap = lines_like(numel(Mt_list));
    xt = linspace(EbB(1), EbB(end), 200);
    hl = []; lg = {};
    for im = 1:numel(Mt_list)
        L = Mt_list(im) - K + 1;
        h = semilogy(ax, xt, theory_ber('QPSK', 'RAYL', xt, L), '-', 'Color', cmap(im, :), 'LineWidth', 1.1);
        r = resB{im, 1}; ok = r.Nerr >= 10;
        semilogy(ax, r.EbN0_dB(ok), r.BER(ok), 'o', 'Color', cmap(im, :), 'MarkerSize', 4, ...
            'MarkerFaceColor', cmap(im, :));
        r = resB{im, 2}; ok = r.Nerr >= 10;
        semilogy(ax, r.EbN0_dB(ok), r.BER(ok), 'x--', 'Color', cmap(im, :), 'MarkerSize', 5);
        hl(end + 1) = h; lg{end + 1} = sprintf('M_t = %d (L = %d)', Mt_list(im), L); %#ok<AGROW>
    end
    set(ax, 'YScale', 'log'); ylim(ax, [1e-5 0.5]); xlim(ax, [EbB(1) EbB(end)]);
    xlabel(ax, 'E_b/N_0 (dB)'); ylabel(ax, 'BER (QPSK)');
    title(ax, 'BD: o (sim.), - (teoria \Gamma(L)) | ZF: x--');
    legend(ax, hl, lg, 'Location', 'southwest', 'FontSize', 7);
    style_ax(ax);
    ax = subplot(1, 2, 2); hold(ax, 'on');
    i10 = find(EbB == 10, 1); if isempty(i10), i10 = round(numel(EbB) / 2); end
    mk = {'o-', 's-', '^-'};
    for ip = 1:numel(precB)
        cap = zeros(1, numel(Mt_list)); ci = cap;
        for im = 1:numel(Mt_list)
            cap(im) = resB{im, ip}.Capacity(i10); ci(im) = resB{im, ip}.Capacity_CI(i10);
        end
        he = errorbar(ax, Mt_list, cap, ci, mk{ip});
        set(he, 'LineWidth', 1.3, 'MarkerSize', 5);
    end
    xlabel(ax, 'M_t (K = 16)'); ylabel(ax, 'Capacidade de soma (bit/s/Hz)');
    title(ax, sprintf('E_b/N_0 = %d dB (Es = 1 por stream)', EbB(i10)));
    legend(ax, {'BD (SVD)', 'ZF', 'MMSE'}, 'Location', 'southeast');
    style_ax(ax);
    save_fig(f, fullfile(fig_dir, 'Extra_B_antenas_excesso.png'));

    %% ---------------- C) regularizacao do MMSE ----------------
    fprintf('C) varrimento da regularizacao do MMSE (cenario 1a) ...\n');
    M = 16; Kc = 16;
    cvec = logspace(-2, 2, 17);
    EbC = [0 10 20];
    if quick, nch = 200; elseif longo, nch = 20000; else, nch = 3000; end
    rateC = zeros(numel(EbC), numel(cvec)); errC = rateC; bitsC = rateC;
    rateZF = zeros(numel(EbC), 1); rateMRT = rateZF;
    for ich = 1:nch
        H = gen_channel(M, Kc, 1, 1, 'RAYL');
        [Wz, ~, ~] = precoder_zf(H);
        [Pz, Iz] = stream_powers(H, Wz, [], Kc, 1);
        Wm = H' * sqrt(Kc / sum(abs(H(:)).^2));            % MRT, trace = Kc
        [Pm, Im] = stream_powers(H, Wm, [], Kc, 1);
        for ie = 1:numel(EbC)
            s2 = 1 / (2 * 10^(EbC(ie) / 10));
            rateZF(ie) = rateZF(ie) + sum(log2(1 + Pz ./ (Iz + s2)));
            rateMRT(ie) = rateMRT(ie) + sum(log2(1 + Pm ./ (Im + s2)));
            bits = randi([0 1], 2 * Kc, 1);
            x = modulate_bits(bits, 'QPSK');
            nz = sqrt(s2 / 2) * (randn(Kc, 1) + 1j * randn(Kc, 1));
            for ic = 1:numel(cvec)
                [W, ~, g] = precoder_mmse(H, cvec(ic) * s2);
                [Ps, Pi] = stream_powers(H, W, [], Kc, 1);
                rateC(ie, ic) = rateC(ie, ic) + sum(log2(1 + Ps ./ (Pi + s2)));
                y = (H * (W * x) + nz) ./ g;
                bh = demodulate_symbols(y, 'QPSK');
                errC(ie, ic) = errC(ie, ic) + sum(bh ~= bits);
                bitsC(ie, ic) = bitsC(ie, ic) + numel(bits);
            end
        end
    end
    rateC = rateC / nch; rateZF = rateZF / nch; rateMRT = rateMRT / nch;
    berC = errC ./ bitsC;
    R.C.c = cvec; R.C.EbN0_dB = EbC; R.C.rate = rateC; R.C.ber = berC; R.C.nerr = errC;
    R.C.rateZF = rateZF; R.C.rateMRT = rateMRT; R.C.nch = nch;

    f = new_fig('Extra C', 16, 7);
    colsC = [0 0.447 0.741; 0.85 0.325 0.098; 0.466 0.674 0.188];
    ax = subplot(1, 2, 1); hold(ax, 'on');
    hC = zeros(1, numel(EbC)); lgC = cell(1, numel(EbC));
    for ie = 1:numel(EbC)
        hC(ie) = semilogx(ax, cvec, rateC(ie, :), 'o-', 'Color', colsC(ie, :), 'LineWidth', 1.3, 'MarkerSize', 4);
        semilogx(ax, [cvec(1) cvec(end)], rateZF(ie) * [1 1], ':', 'Color', colsC(ie, :));
        semilogx(ax, [cvec(1) cvec(end)], rateMRT(ie) * [1 1], '--', 'Color', colsC(ie, :));
        lgC{ie} = sprintf('E_b/N_0 = %d dB', EbC(ie));
    end
    yl = get(ax, 'YLim'); plot(ax, [1 1], yl, 'k-', 'LineWidth', 0.8);
    set(ax, 'XScale', 'log'); xlim(ax, [cvec(1) cvec(end)]);
    xlabel(ax, 'c  (\alpha = c\cdot\sigma^2)'); ylabel(ax, 'Taxa de soma (bit/s/Hz)');
    title(ax, '1a: MMSE (o), ZF (:), MRT (--)');
    legend(ax, hC, lgC, 'Location', 'southwest', 'FontSize', 7);
    style_ax(ax);
    ax = subplot(1, 2, 2); hold(ax, 'on');
    for ie = 1:numel(EbC)
        ok = errC(ie, :) >= 5;
        semilogy(ax, cvec(ok), berC(ie, ok), 'o-', 'Color', colsC(ie, :), 'LineWidth', 1.3, 'MarkerSize', 4);
    end
    set(ax, 'XScale', 'log', 'YScale', 'log'); xlim(ax, [cvec(1) cvec(end)]);
    yl = get(ax, 'YLim'); plot(ax, [1 1], yl, 'k-', 'LineWidth', 0.8);
    xlabel(ax, 'c  (\alpha = c\cdot\sigma^2)'); ylabel(ax, 'BER (QPSK)');
    title(ax, 'c = 1: \rho_{opt} = K\sigma^2/P_T');
    legend(ax, lgC, 'Location', 'northwest', 'FontSize', 7);
    style_ax(ax);
    save_fig(f, fullfile(fig_dir, 'Extra_C_regularizacao_MMSE.png'));
    for ie = 1:numel(EbC)
        [~, ib] = max(rateC(ie, :));
        fprintf('   Eb/N0 = %2d dB: c otimo (taxa) = %.2f | taxa(c=1) = %.1f, ZF = %.1f, MRT = %.1f bit/s/Hz\n', ...
            EbC(ie), cvec(ib), rateC(ie, cvec == 1), rateZF(ie), rateMRT(ie));
    end

    %% ---------------- D) taxa de soma: escalar vs conjunta, DPC ----------------
    fprintf('D) taxa de soma (Tenenbaum & Adve) ...\n');
    cfgD = [4 2 2; 16 2 8];                     % [Mt K Nr]
    snrD = 0:2:20;                               % SNR = P_T / sigma^2 (dB), como no artigo
    if quick, nchD = 20; nit = 30; elseif longo, nchD = 2000; nit = 80; else, nchD = 300; nit = 60; end
    names = {'ZF', 'BD (SVD)', 'MMSE escalar', 'MMSE conjunta', 'DPC (capacidade BC)', 'Limite cooperativo'};
    D = zeros(2, numel(names), numel(snrD));
    for ic = 1:2
        Mt = cfgD(ic, 1); Kd = cfgD(ic, 2); Nr = cfgD(ic, 3); Mr = Kd * Nr;
        for ich = 1:nchD
            H = gen_channel(Mt, Kd, Nr, 1, 'RAYL');
            [Wz, ~, ~] = precoder_zf(H);
            [Ws, Us, ~, ~] = precoder_svd(H, Kd, Nr);
            lam = svd(H).^2;
            for is = 1:numel(snrD)
                s2 = Mr / 10^(snrD(is) / 10);
                [Ps, Pi] = stream_powers(H, Wz, [], Kd, Nr);
                D(ic, 1, is) = D(ic, 1, is) + sum(log2(1 + Ps ./ (Pi + s2)));
                [Ps, Pi, nf] = stream_powers(H, Ws, Us, Kd, Nr);
                D(ic, 2, is) = D(ic, 2, is) + sum(log2(1 + Ps ./ (Pi + s2 * nf)));
                [Wm, ~, ~] = precoder_mmse(H, s2);
                [Ps, Pi] = stream_powers(H, Wm, [], Kd, Nr);
                D(ic, 3, is) = D(ic, 3, is) + sum(log2(1 + Ps ./ (Pi + s2)));
                D(ic, 4, is) = D(ic, 4, is) + joint_rate(H, Wm, Kd, Nr, s2);
                D(ic, 5, is) = D(ic, 5, is) + dpc_sum_rate(H, Kd, Nr, Mr, s2, nit);
                D(ic, 6, is) = D(ic, 6, is) + waterfill_capacity(lam / s2, Mr);
            end
        end
    end
    D = D / nchD;
    R.D.cfg = cfgD; R.D.snr_dB = snrD; R.D.names = names; R.D.rate = D; R.D.nch = nchD;

    f = new_fig('Extra D', 16, 7.5);
    stl = {'x-', 's-', 'o-', 'o--', 'k-', 'k:'};
    ttl = {'K = 2, M_t = 4, N_r = 2 (Fig. 2 de Tenenbaum & Adve)', 'Cenario 1b: K = 2, M_t = 16, N_r = 8'};
    for ic = 1:2
        ax = subplot(1, 2, ic); hold(ax, 'on');
        for q = 1:numel(names)
            plot(ax, snrD, squeeze(D(ic, q, :)), stl{q}, 'LineWidth', 1.3, 'MarkerSize', 4);
        end
        xlabel(ax, 'SNR = P_T/\sigma^2 (dB)'); ylabel(ax, 'Taxa de soma (bit/s/Hz)');
        title(ax, ttl{ic}, 'FontSize', 8);
        if ic == 1, legend(ax, names, 'Location', 'northwest', 'FontSize', 7); end
        style_ax(ax);
    end
    save_fig(f, fullfile(fig_dir, 'Extra_D_soma_taxas_Tenenbaum.png'));
    for ic = 1:2
        fprintf('   cfg %d @ 20 dB: ZF %.1f | BD %.1f | MMSE esc. %.1f | MMSE conj. %.1f | DPC %.1f | coop. %.1f\n', ...
            ic, D(ic, :, end));
    end

    %% ---------------- E) MMSE do cenario 2a vs teoria de sistema grande ----------------
    fres = fullfile(this_dir, 'Fase1_results.mat');
    if exist(fres, 'file')
        fprintf('E) cenario 2a vs teoria (de Fase1_results.mat) ...\n');
        S = load(fres);
        res2a = S.all_results{3};
        f = new_fig('Extra E', 16, 7);
        modes = {'QPSK', '16QAM'};
        for im = 1:2
            ax = subplot(1, 2, im); hold(ax, 'on');
            rm = find_res(res2a, 'MMSE', modes{im});
            rs = find_res(res2a, 'SVD', modes{im});
            rz = find_res(res2a, 'ZF', modes{im});
            x = rm.EbN0_dB(:);
            xt = linspace(x(1), x(end), 300).';
            nbs = 2 * im;
            rho = 512 * nbs * 10.^(xt / 10);                 % Mt * Es/N0
            sinr = (-1 + sqrt(1 + 4 * rho)) / 2;             % sistema grande, K = M
            ber_m = theory_ber(modes{im}, 'AWGN', 10 * log10(sinr / nbs), 1);
            semilogy(ax, xt, ber_m, 'b-', 'LineWidth', 1.3);
            semilogy(ax, xt, theory_ber(modes{im}, 'RAYL', xt, 1), 'k:', 'LineWidth', 1.3);
            plot_sim(ax, rm, 'bo'); plot_sim(ax, rs, 'rs'); plot_sim(ax, rz, 'gx');
            set(ax, 'YScale', 'log'); ylim(ax, [1e-6 0.5]); xlim(ax, [x(1) x(end)]);
            xlabel(ax, 'E_b/N_0 (dB)'); ylabel(ax, 'BER');
            title(ax, sprintf('Cenario 2a (512x512), %s', modes{im}));
            legend(ax, {'MMSE: teoria sistema grande', 'SISO Rayleigh (= BD exato)', ...
                'MMSE sim.', 'BD sim.', 'ZF sim.'}, 'Location', 'southwest', 'FontSize', 7);
            style_ax(ax);
        end
        save_fig(f, fullfile(fig_dir, 'Extra_E_MMSE_teoria_2a.png'));
    else
        fprintf('E) Fase1_results.mat nao encontrado: figura E saltada (correr Fase1 antes).\n');
    end

    save(fullfile(this_dir, 'Extra_Fase1_results.mat'), 'R');
    fprintf('=== EXTRA FASE 1 concluido em %.1f min (figuras em %s) ===\n', toc(t_all) / 60, fig_dir);
end

% =========================================================================
function R = joint_rate(H, W, K, Nr, s2)
% Taxa de soma com detecao conjunta dos streams de cada utilizador e
% interferencia multiutilizador tratada como ruido (Tenenbaum & Adve, eq. (3)).
    R = 0;
    for k = 1:K
        idx = (k - 1) * Nr + (1:Nr);
        oth = setdiff(1:size(W, 2), idx);
        Hk = H(idx, :);
        A = Hk * W(:, idx);
        B = Hk * W(:, oth);
        Cin = B * B' + s2 * eye(Nr);
        M = eye(Nr) + Cin \ (A * A');
        R = R + real(log2(det(M)));
    end
end

function C = dpc_sum_rate(H, K, Nr, P, s2, nit)
% Capacidade de soma do canal de difusao (DPC), pela dualidade com o MAC e
% sum-power iterative water-filling com media (Jindal et al., IEEE T-IT 2005,
% Algoritmo 2). Ruido normalizado: canal H/sqrt(s2), potencia total P.
    Mt = size(H, 2);
    Hn = H / sqrt(s2);
    Q = cell(K, 1);
    for k = 1:K, Q{k} = (P / (K * Nr)) * eye(Nr); end
    for it = 1:nit
        lamall = []; Uall = cell(K, 1); nlam = zeros(K, 1);
        for k = 1:K
            Z = eye(Mt);
            for j = [1:k - 1, k + 1:K]
                Hj = Hn((j - 1) * Nr + (1:Nr), :);
                Z = Z + Hj' * Q{j} * Hj;
            end
            Z = (Z + Z') / 2;
            [V, Dz] = eig(Z);
            Zm = V * diag(1 ./ sqrt(max(real(diag(Dz)), eps))) * V';
            G = Hn((k - 1) * Nr + (1:Nr), :) * Zm;
            GG = (G * G' + (G * G')') / 2;
            [Uk, Dk] = eig(GG);
            Uall{k} = Uk;
            lamall = [lamall; max(real(diag(Dk)), 0)]; %#ok<AGROW>
            nlam(k) = Nr;
        end
        [~, p] = waterfill_capacity(lamall, P);
        pos = 0;
        for k = 1:K
            pk = p(pos + (1:nlam(k))); pos = pos + nlam(k);
            Qnew = Uall{k} * diag(pk) * Uall{k}';
            Q{k} = Qnew / K + Q{k} * (K - 1) / K;
        end
    end
    S = eye(Mt);
    for k = 1:K
        Hk = Hn((k - 1) * Nr + (1:Nr), :);
        S = S + Hk' * Q{k} * Hk;
    end
    C = real(log2(det((S + S') / 2)));
end

function r = find_res(res, prec, mode)
    r = [];
    for i = 1:numel(res)
        if strcmp(res{i}.config.precoder, prec) && strcmp(res{i}.config.mode, mode)
            r = res{i}; return;
        end
    end
end

function plot_sim(ax, r, st)
    if isempty(r), return; end
    ok = r.Nerr >= 10;
    semilogy(ax, r.EbN0_dB(ok), r.BER(ok), st, 'MarkerSize', 5, 'LineWidth', 1.1);
end

function f = new_fig(name, w_cm, h_cm)
    vis = 'off';
    if usejava('desktop'), vis = 'on'; end
    f = figure('Name', name, 'Color', 'w', 'Visible', vis, 'Units', 'centimeters', ...
        'Position', [2 2 w_cm h_cm], 'PaperUnits', 'centimeters', ...
        'PaperPosition', [0 0 w_cm h_cm], 'PaperSize', [w_cm h_cm]);
    try
        theme(f, 'light');     % R2025a+ (MATLAB Online em tema escuro)
    catch
    end
end

function style_ax(ax)
    k = [0.15 0.15 0.15];
    set(ax, 'Color', 'w', 'XColor', k, 'YColor', k, 'FontSize', 8, 'Box', 'on');
    grid(ax, 'on');
    try
        set(ax, 'GridColor', k, 'MinorGridColor', k);
    catch
    end
    t = get(ax, 'Title'); set(t, 'Color', 'k');
    set(get(ax, 'XLabel'), 'Color', 'k'); set(get(ax, 'YLabel'), 'Color', 'k');
    lgs = findobj(ancestor(ax, 'figure'), 'Type', 'legend');
    for i = 1:numel(lgs)
        try
            set(lgs(i), 'Color', 'w', 'TextColor', 'k', 'EdgeColor', k);
        catch
        end
    end
end

function save_fig(f, path)
    print(f, path, '-dpng', '-r200');
    close(f);
end

function c = lines_like(n)
    base = [0 0.447 0.741; 0.85 0.325 0.098; 0.929 0.694 0.125; 0.494 0.184 0.556; ...
            0.466 0.674 0.188; 0.301 0.745 0.933; 0.635 0.078 0.184];
    c = base(mod(0:n - 1, size(base, 1)) + 1, :);
end

function set_seed(seed)
    try
        rng(seed, 'twister');
    catch
        rand('twister', seed); randn('state', seed); %#ok<RAND>
    end
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end