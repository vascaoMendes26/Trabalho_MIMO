function plot_results(results_arr, scenario_title, save_dir, opts)
% PLOT_RESULTS  Graficos de BER, EVM e capacidade de um conjunto de simulacoes.
%
%   plot_results(results_arr, scenario_title, save_dir, opts)
%
%   results_arr    - cell array de structs devolvidas por run_simulation
%   scenario_title - titulo (tambem usado no nome dos ficheiros PNG)
%   save_dir       - pasta de destino das figuras (omissao: ./figures)
%   opts (opcional):
%       .dedupe_capacity  (false) so desenha 1 curva por tecnica (a capacidade
%                         nao depende da modulacao)
%       .theory           (true)  curvas de referencia teoricas de BER (SISO,
%                         AWGN e Rayleigh) para as modulacoes presentes
%       .ber_floor        (true)  mostra o limite de resolucao estatistica da BER
%
%   - BER: pontos sem erros nao sao desenhados (so ha limite superior); o
%     limite de resolucao (3/Nbits, regra dos 3, IC 95 %) e mostrado a tracejado.
%   - EVM: media por slot; linhas = limiares 5G (3GPP TS 38.104).
%   - Capacidade: sum log2(1+SINR); a tracejado preto o limite cooperativo
%     (water-filling sobre H) e a ponto-tracejado a capacidade maxima
%     atingivel com water-filling sobre os streams efetivos (quando existe).

    if nargin < 3 || isempty(save_dir)
        save_dir = fullfile(fileparts(mfilename('fullpath')), 'figures');
    end
    if nargin < 4 || isempty(opts), opts = struct(); end
    dedupe  = getopt(opts, 'dedupe_capacity', false);
    theory  = getopt(opts, 'theory', true);
    floor_on = getopt(opts, 'ber_floor', true);

    if ~exist(save_dir, 'dir'), mkdir(save_dir); end
    safe_name = regexprep(scenario_title, '[^a-zA-Z0-9_-]', '_');

    n = numel(results_arr);
    colors  = lines(max(n, 7));
    markers = {'o', 's', 'd', '^', 'v', '>', '<', 'p', 'h', '*'};
    labels  = cellfun(@(r) r.label, results_arr, 'UniformOutput', false);
    x_lim   = [min(results_arr{1}.EbN0_dB) max(results_arr{1}.EbN0_dB)];
    batch = ~usejava('desktop') || ~isequal(getappdata(0, 'mimo_show_figs'), true);
    thr     = evm_thresholds();

    % ================================================================ BER
    f1 = figure('Name', ['BER - ' scenario_title], 'NumberTitle', 'off', 'Color', 'w');
    if batch, set(f1, 'Visible', 'off'); end
    hold on; grid on;
    leg = {}; nb_all = [];
    for i = 1:n
        r  = results_arr{i};
        y  = r.BER; y(r.Nerr == 0) = NaN;
        mk = markers{mod(i-1, numel(markers)) + 1};
        semilogy(r.EbN0_dB, y, [mk '-'], 'Color', colors(i,:), 'LineWidth', 1.6, ...
            'MarkerSize', 6, 'MarkerFaceColor', 'w');
        leg{end+1} = labels{i}; %#ok<AGROW>
        nb_all = [nb_all; r.Nbits(:)]; %#ok<AGROW>
    end
    if theory
        modes_present = unique(cellfun(@(r) r.config.mode, results_arr, 'UniformOutput', false));
        xx = linspace(x_lim(1), x_lim(2), 200);
        for mi = 1:numel(modes_present)
            md = modes_present{mi};
            semilogy(xx, theory_ber(md, 'RAYL', xx, 1), 'k:', 'LineWidth', 1.3);
            leg{end+1} = sprintf('Teoria SISO Rayleigh (%s)', md); %#ok<AGROW>
            semilogy(xx, theory_ber(md, 'AWGN', xx, 1), 'k-.', 'LineWidth', 1.0);
            leg{end+1} = sprintf('Teoria AWGN (%s)', md); %#ok<AGROW>
        end
    end
    res = 3 / max(nb_all);
    ymin = 10^floor(log10(res));
    ymin = min(max(ymin, 1e-7), 1e-4);
    if floor_on
        semilogy(x_lim, [res res], '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.0);
        leg{end+1} = 'Resolucao estatistica (3/N_{bits})';
    end
    set(gca, 'YScale', 'log');
    ylim([ymin 1]); xlim(x_lim);
    xlabel('E_b/N_0 (dB)', 'FontSize', 12); ylabel('BER', 'FontSize', 12);
    title(['BER vs E_b/N_0 - ' scenario_title], 'FontSize', 12, 'Interpreter', 'none');
    legend(leg, 'Location', 'southwest', 'FontSize', 8);
    hold off;
    print(f1, fullfile(save_dir, [safe_name '_BER.png']), '-dpng', '-r200');

    % ================================================================ EVM
    f2 = figure('Name', ['EVM - ' scenario_title], 'NumberTitle', 'off', 'Color', 'w');
    if batch, set(f2, 'Visible', 'off'); end
    hold on; grid on;
    leg = {};
    for i = 1:n
        r  = results_arr{i};
        mk = markers{mod(i-1, numel(markers)) + 1};
        plot(r.EbN0_dB, r.EVM, [mk '-'], 'Color', colors(i,:), 'LineWidth', 1.6, ...
            'MarkerSize', 6, 'MarkerFaceColor', 'w');
        leg{end+1} = labels{i}; %#ok<AGROW>
    end
    tl_col = {[0.85 0.1 0.1], [0.8 0.2 0.8], [0.1 0.3 0.9], [0.1 0.1 0.1]};
    for t = 1:numel(thr.values)
        plot(x_lim, [thr.values(t) thr.values(t)], '--', 'Color', tl_col{t}, 'LineWidth', 1.0);
        text(x_lim(1) + 0.02*diff(x_lim), thr.values(t) + 1.3, ...
            sprintf('%s (%.1f%%)', thr.names{t}, thr.values(t)), 'FontSize', 8, 'Color', tl_col{t});
    end
    ymax = max(cellfun(@(r) max(r.EVM), results_arr));
    ylim([0 max(40, min(120, 1.1*ymax))]); xlim(x_lim);
    xlabel('E_b/N_0 (dB)', 'FontSize', 12); ylabel('EVM medio por slot (%)', 'FontSize', 12);
    title(['EVM vs E_b/N_0 - ' scenario_title ' [limiares: ' thr.source ']'], ...
        'FontSize', 11, 'Interpreter', 'none');
    legend(leg, 'Location', 'northeast', 'FontSize', 8);
    hold off;
    print(f2, fullfile(save_dir, [safe_name '_EVM.png']), '-dpng', '-r200');

    % ================================================================ Capacidade
    f3 = figure('Name', ['Capacity - ' scenario_title], 'NumberTitle', 'off', 'Color', 'w');
    if batch, set(f3, 'Visible', 'off'); end
    hold on; grid on;
    leg = {}; seen = {}; k = 0;
    for i = 1:n
        r   = results_arr{i};
        key = strtrim(regexprep(r.label, '16QAM|QPSK', ''));
        if dedupe && any(strcmp(seen, key)), continue; end
        seen{end+1} = key; k = k + 1; %#ok<AGROW>
        mk = markers{mod(k-1, numel(markers)) + 1};
        errorbar(r.EbN0_dB, r.Capacity, r.Capacity_CI, [mk '-'], 'Color', colors(k,:), ...
            'LineWidth', 1.6, 'MarkerSize', 6, 'MarkerFaceColor', 'w');
        if dedupe, leg{end+1} = key; else, leg{end+1} = r.label; end %#ok<AGROW>
    end
    r1 = results_arr{1};
    if any(~isnan(r1.Capacity_WF))
        plot(r1.EbN0_dB, r1.Capacity_WF, 'k--', 'LineWidth', 2.0);
        leg{end+1} = 'Limite cooperativo (water-filling sobre H)';
    end
    if dedupe
        done = {};
        for i = 1:n
            r = results_arr{i};
            key = strtrim(regexprep(r.label, '16QAM|QPSK', ''));
            if any(strcmp(done, key)), continue; end
            done{end+1} = key; %#ok<AGROW>
            if any(~isnan(r.Capacity_PA))
                plot(r.EbN0_dB, r.Capacity_PA, '-.', 'LineWidth', 1.4, ...
                    'Color', colors(numel(done), :) * 0.6);
                leg{end+1} = [key ' + water-filling nos streams']; %#ok<AGROW>
            end
        end
    end
    xlim(x_lim);
    xlabel('E_b/N_0 (dB)', 'FontSize', 12);
    ylabel('Capacidade de soma (bits/s/Hz)', 'FontSize', 12);
    title(['Capacidade vs E_b/N_0 - ' scenario_title], 'FontSize', 12, 'Interpreter', 'none');
    legend(leg, 'Location', 'northwest', 'FontSize', 8);
    hold off;
    print(f3, fullfile(save_dir, [safe_name '_Capacity.png']), '-dpng', '-r200');

    if batch, close(f1); close(f2); close(f3); end
end

function v = getopt(s, name, default)
    if isfield(s, name) && ~isempty(s.(name)), v = s.(name); else, v = default; end
end
