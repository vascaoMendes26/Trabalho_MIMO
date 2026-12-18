function extra_fase2(quick)
% EXTRA_FASE2  Analises adicionais da Fase 2 (CSI imperfeita, H_est = H + E).
%
%   extra_fase2          % estatistica completa (~5-10 min no MATLAB Online)
%   extra_fase2(true)    % ensaio rapido (~1 min)
%   extra_fase2(2)       % estatistica longa para o PC fixo (~1-2 h)
%
%   Extra_F_patamar_SIR.png  - SIR do ZF em funcao de sigma_e^2 para Mt = K
%                              (16x16, 512x512) e Mt > K (32x16, 64x16). Com
%                              Mt = K a fuga do erro de estimacao cresce com o
%                              numero de streams e nao ha ganho de agregado para
%                              a compensar; com antenas em excesso o patamar sobe
%                              com Mt - K. Teoria (tracejado):
%                                  SIR ~ E[beta^2] / (sigma_e^2 (K - 1)),
%                              beta^2 = ganho do ZF com CSI perfeita
%                              (E[beta^2] = Mt - K para Mt > K).
%   Extra_G_MMSE_robusto.png - MMSE com regularizacao que inclui o erro de
%                              estimacao (o Overview, p. 60774, refere que a
%                              regularizacao deve depender tambem da incerteza do
%                              canal). Com o modelo LMMSE H = H_est/(1+e) + E~,
%                              var(E~) = e/(1+e), e a regra de Peel et al.
%                              (alpha = K sigma_eff^2 / P_T, aqui P_T = Mr):
%                                  alpha_rob = (1+e)^2 sigma^2 + (1+e) e Mr
%                              (derivacao propria; verificada pelo varrimento de
%                              alpha no painel d).

    if nargin < 1 || isempty(quick), quick = 0; end
    nivel = double(quick);        % 0 = normal | 1 (true) = rapido | 2 = longo (PC fixo)
    longo = (nivel == 2);
    quick = (nivel == 1);
    this_dir = fileparts(mfilename('fullpath'));
    if isempty(this_dir), this_dir = pwd; end
    fig_dir = fullfile(this_dir, 'figures');
    if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end
    set_seed(2027);
    t_all = tic;
    R = struct();
    fprintf('\n=== EXTRA FASE 2 %s%s===\n', ternary(quick, '[MODO RAPIDO] ', ''), ternary(longo, '[MODO LONGO] ', ''));

    %% ---------------- F) patamar de SIR do ZF ----------------
    fprintf('F) patamar de SIR do ZF vs sigma_e^2 ...\n');
    cfgF = [16 16; 32 16; 64 16; 512 512];       % [Mt K]
    se2 = [0.001 0.002 0.005 0.01 0.02 0.05 0.1 0.2];
    if quick, nchF = [200 200 200 3]; elseif longo, nchF = [30000 30000 30000 200]; else, nchF = [3000 3000 3000 30]; end
    SIR = zeros(size(cfgF, 1), numel(se2));
    Eb2 = zeros(size(cfgF, 1), 1);          % E[beta^2] do ZF com CSI perfeita
    for c = 1:size(cfgF, 1)
        Mt = cfgF(c, 1); K = cfgF(c, 2);
        for ie = 1:numel(se2)
            ps = 0; pi_ = 0;
            for ich = 1:nchF(c)
                H = gen_channel(Mt, K, 1, 1, 'RAYL');
                He = add_channel_error(H, se2(ie));
                [W, ~, ~] = precoder_zf(He);
                [Ps, Pi] = stream_powers(H, W, [], K, 1);
                ps = ps + mean(Ps); pi_ = pi_ + mean(Pi);
                [~, ~, g0] = precoder_zf(H);
                Eb2(c) = Eb2(c) + g0(1)^2;
            end
            SIR(c, ie) = 10 * log10(ps / pi_);
        end
        fprintf('   Mt=%3d K=%3d: SIR(dB) = %s\n', Mt, K, sprintf('%6.1f', SIR(c, :)));
    end
    Eb2 = Eb2 ./ (nchF(:) * numel(se2));
    R.F.cfg = cfgF; R.F.se2 = se2; R.F.SIR_dB = SIR; R.F.E_beta2 = Eb2;

    f = new_fig('Extra F', 12, 8);
    ax = axes('Parent', f); hold(ax, 'on');
    cols = [0 0.447 0.741; 0.466 0.674 0.188; 0.494 0.184 0.556; 0.85 0.325 0.098];
    lg = {};
    for c = 1:size(cfgF, 1)
        semilogx(ax, se2, SIR(c, :), 'o-', 'Color', cols(c, :), 'LineWidth', 1.4, 'MarkerSize', 5);
        lg{end + 1} = sprintf('%dx%d sim.', cfgF(c, 1), cfgF(c, 2)); %#ok<AGROW>
    end
    for c = 1:size(cfgF, 1)
        K = cfgF(c, 2);
        semilogx(ax, se2, 10 * log10(Eb2(c) ./ (se2 * (K - 1))), '--', 'Color', cols(c, :), 'LineWidth', 1.1);
    end
    lg{end + 1} = 'teoria: E[\beta^2]/(\sigma_e^2 (K-1))';
    set(ax, 'XScale', 'log');
    xlabel(ax, '\sigma_e^2'); ylabel(ax, 'SIR do ZF (dB)');
    title(ax, 'Patamar de interferencia por erro de estimacao (ZF)');
    legend(ax, lg, 'Location', 'southwest', 'FontSize', 7);
    style_ax(ax);
    save_fig(f, fullfile(fig_dir, 'Extra_F_patamar_SIR.png'));

    %% ---------------- G) MMSE robusto ----------------
    fprintf('G) MMSE com regularizacao robusta ...\n');
    EbG = -4:4:36;
    se2G = [0.01 0.1];
    if quick, nchG = 200; nch512 = 1; elseif longo, nchG = 30000; nch512 = 20; else, nchG = 3000; nch512 = 4; end
    names = {'ZF', 'MMSE (\alpha = \sigma^2)', 'MMSE robusto (\alpha_{rob})'};
    berG = zeros(numel(se2G), 3, numel(EbG)); errG = berG; bitsG = berG;
    M = 16; K = 16; Mr = K;
    for ich = 1:nchG
        H = gen_channel(M, K, 1, 1, 'RAYL');
        for is = 1:numel(se2G)
            e = se2G(is);
            He = add_channel_error(H, e);
            [Wz, ~, gz] = precoder_zf(He);
            for ie = 1:numel(EbG)
                s2 = 1 / (2 * 10^(EbG(ie) / 10));
                bits = randi([0 1], 2 * K, 1);
                x = modulate_bits(bits, 'QPSK');
                nz = sqrt(s2 / 2) * (randn(K, 1) + 1j * randn(K, 1));
                for q = 1:3
                    switch q
                        case 1
                            W = Wz; g = gz;
                        case 2
                            [W, ~, g] = precoder_mmse(He, s2);
                        otherwise
                            [W, ~, g] = precoder_mmse(He, alpha_rob(s2, e, Mr));
                    end
                    y = (H * (W * x) + nz) ./ g;       % equalizacao com o ganho estimado
                    bh = demodulate_symbols(y, 'QPSK');
                    errG(is, q, ie) = errG(is, q, ie) + sum(bh ~= bits);
                    bitsG(is, q, ie) = bitsG(is, q, ie) + numel(bits);
                end
            end
        end
    end
    berG = errG ./ bitsG;

    % taxa de soma 512x512 (canal real, interferencia tratada como ruido)
    se2R = [0.001 0.01];
    rate512 = zeros(numel(se2R), 3, numel(EbG));
    M5 = 512;
    for ich = 1:nch512
        H = gen_channel(M5, M5, 1, 1, 'RAYL');
        for is = 1:numel(se2R)
            e = se2R(is);
            He = add_channel_error(H, e);
            [Wz, ~, ~] = precoder_zf(He);
            [Pz, Iz] = stream_powers(H, Wz, [], M5, 1);
            for ie = 1:numel(EbG)
                s2 = 1 / (2 * 10^(EbG(ie) / 10));
                rate512(is, 1, ie) = rate512(is, 1, ie) + sum(log2(1 + Pz ./ (Iz + s2)));
                [W, ~, ~] = precoder_mmse(He, s2);
                [Ps, Pi] = stream_powers(H, W, [], M5, 1);
                rate512(is, 2, ie) = rate512(is, 2, ie) + sum(log2(1 + Ps ./ (Pi + s2)));
                [W, ~, ~] = precoder_mmse(He, alpha_rob(s2, e, M5));
                [Ps, Pi] = stream_powers(H, W, [], M5, 1);
                rate512(is, 3, ie) = rate512(is, 3, ie) + sum(log2(1 + Ps ./ (Pi + s2)));
            end
        end
    end
    rate512 = rate512 / nch512;

    % varrimento de alpha (16x16, Eb/N0 = 20 dB)
    cvec = logspace(-1, 3, 17);
    EbS = 20; s2S = 1 / (2 * 10^(EbS / 10));
    se2S = [0.001 0.01 0.1];
    rateS = zeros(numel(se2S), numel(cvec));
    if quick, nchS = 100; elseif longo, nchS = 10000; else, nchS = 1500; end
    for ich = 1:nchS
        H = gen_channel(M, K, 1, 1, 'RAYL');
        for is = 1:numel(se2S)
            He = add_channel_error(H, se2S(is));
            for ic = 1:numel(cvec)
                [W, ~, ~] = precoder_mmse(He, cvec(ic) * s2S);
                [Ps, Pi] = stream_powers(H, W, [], K, 1);
                rateS(is, ic) = rateS(is, ic) + sum(log2(1 + Ps ./ (Pi + s2S)));
            end
        end
    end
    rateS = rateS / nchS;
    R.G.EbN0_dB = EbG; R.G.se2 = se2G; R.G.names = names; R.G.ber = berG; R.G.nerr = errG;
    R.G.rate512 = rate512; R.G.se2_512 = se2R; R.G.c = cvec; R.G.rate_sweep = rateS;
    R.G.se2_sweep = se2S; R.G.EbN0_sweep = EbS;

    f = new_fig('Extra G', 16, 13);
    st = {'x--', 'o-', 's-'};
    cl = [0.466 0.674 0.188; 0 0.447 0.741; 0.85 0.325 0.098];
    for is = 1:2
        ax = subplot(2, 2, is); hold(ax, 'on');
        for q = 1:3
            b = squeeze(berG(is, q, :)); n = squeeze(errG(is, q, :)); ok = n >= 5;
            semilogy(ax, EbG(ok), b(ok), st{q}, 'Color', cl(q, :), 'LineWidth', 1.3, 'MarkerSize', 4);
        end
        set(ax, 'YScale', 'log'); xlim(ax, [EbG(1) EbG(end)]);
        xlabel(ax, 'E_b/N_0 (dB)'); ylabel(ax, 'BER (QPSK)');
        title(ax, sprintf('16x16, \\sigma_e^2 = %g', se2G(is)));
        if is == 1, legend(ax, names, 'Location', 'southwest', 'FontSize', 7); end
        style_ax(ax);
    end
    ax = subplot(2, 2, 3); hold(ax, 'on');
    for is = 1:numel(se2R)
        for q = 1:3
            ls = st{q}; if is == 2, ls = strrep(strrep(ls, '-', ':'), '::', ':'); end
            plot(ax, EbG, squeeze(rate512(is, q, :)), ls, 'Color', cl(q, :), 'LineWidth', 1.2, 'MarkerSize', 4);
        end
    end
    xlabel(ax, 'E_b/N_0 (dB)'); ylabel(ax, 'Taxa de soma (bit/s/Hz)');
    title(ax, sprintf('512x512: \\sigma_e^2 = %g (-) e %g (:)', se2R(1), se2R(2)));
    style_ax(ax);
    ax = subplot(2, 2, 4); hold(ax, 'on');
    cs = [0 0.447 0.741; 0.85 0.325 0.098; 0.466 0.674 0.188];
    lgS = {};
    for is = 1:numel(se2S)
        semilogx(ax, cvec, rateS(is, :), 'o-', 'Color', cs(is, :), 'LineWidth', 1.3, 'MarkerSize', 4);
        lgS{end + 1} = sprintf('\\sigma_e^2 = %g', se2S(is)); %#ok<AGROW>
    end
    yl = get(ax, 'YLim');
    for is = 1:numel(se2S)
        cr = alpha_rob(s2S, se2S(is), Mr) / s2S;
        plot(ax, [cr cr], yl, '--', 'Color', cs(is, :), 'LineWidth', 1.0);
    end
    plot(ax, [1 1], yl, 'k:', 'LineWidth', 1.0);
    set(ax, 'XScale', 'log'); xlim(ax, [cvec(1) cvec(end)]);
    xlabel(ax, 'c  (\alpha = c\cdot\sigma^2)'); ylabel(ax, 'Taxa de soma (bit/s/Hz)');
    title(ax, sprintf('16x16, E_b/N_0 = %d dB: -- \\alpha_{rob}, : \\alpha = \\sigma^2', EbS));
    legend(ax, lgS, 'Location', 'southwest', 'FontSize', 7);
    style_ax(ax);
    save_fig(f, fullfile(fig_dir, 'Extra_G_MMSE_robusto.png'));
    for is = 1:numel(se2S)
        [~, ib] = max(rateS(is, :));
        fprintf('   sigma_e^2 = %g: c otimo (varrimento) = %.1f | c_rob previsto = %.1f\n', ...
            se2S(is), cvec(ib), alpha_rob(s2S, se2S(is), Mr) / s2S);
    end

    save(fullfile(this_dir, 'Extra_Fase2_results.mat'), 'R');
    fprintf('=== EXTRA FASE 2 concluido em %.1f min (figuras em %s) ===\n', toc(t_all) / 60, fig_dir);
end

% =========================================================================
function a = alpha_rob(s2, e, Mr)
% Regularizacao robusta: sigma_eff^2 = (1+e)^2 sigma^2 + (1+e) e Mr
% (modelo LMMSE do erro + alpha = K sigma_eff^2 / P_T com P_T = Mr).
    a = (1 + e)^2 * s2 + (1 + e) * e * Mr;
end

function f = new_fig(name, w_cm, h_cm)
    vis = 'off';
    if usejava('desktop'), vis = 'on'; end
    f = figure('Name', name, 'Color', 'w', 'Visible', vis, 'Units', 'centimeters', ...
        'Position', [2 2 w_cm h_cm], 'PaperUnits', 'centimeters', ...
        'PaperPosition', [0 0 w_cm h_cm], 'PaperSize', [w_cm h_cm]);
    try
        theme(f, 'light');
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
    set(get(ax, 'Title'), 'Color', 'k');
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