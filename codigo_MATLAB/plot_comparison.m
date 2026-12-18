function plot_comparison(all_results, scenarios, precoders, EbN0_dB, fig_dir, prefix)
% PLOT_COMPARISON  Figuras comparativas entre cenarios (um painel por tecnica).
%
%   plot_comparison(all_results, scenarios, precoders, EbN0_dB, fig_dir, prefix)
%
%   Gera: BER (QPSK e 16-QAM), EVM (QPSK e 16-QAM, com o limiar 5G da
%   modulacao) e capacidade de soma. Em cada figura ha um painel por tecnica
%   de pre-codificacao e uma curva por cenario.

if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end
batch = ~usejava('desktop') || ~isequal(getappdata(0, 'mimo_show_figs'), true);
thr = evm_thresholds();
mk = {'o', 's', 'd', '^'};
col = lines(numel(scenarios));
np = numel(precoders);
x_lim = [min(EbN0_dB) max(EbN0_dB)];

metrics = {'BER_QPSK', 'BER_16QAM', 'EVM_QPSK', 'EVM_16QAM', 'Capacity'};
for mi = 1:numel(metrics)
    met = metrics{mi};
    mode = 'QPSK';
    if ~isempty(strfind(met, '16QAM')), mode = '16QAM'; end
    f = figure('Name', [prefix ' ' met], 'NumberTitle', 'off', 'Color', 'w', ...
        'Position', [100 100 360*np 360]);
    if batch, set(f, 'Visible', 'off'); end
    for p = 1:np
        subplot(1, np, p); hold on; grid on;
        leg = {};
        for sc = 1:numel(scenarios)
            r = pick(all_results{sc}, precoders{p}, mode);
            if isempty(r), continue; end
            switch met(1:3)
                case 'BER'
                    y = r.BER; y(r.Nerr == 0) = NaN;
                    semilogy(r.EbN0_dB, y, [mk{sc} '-'], 'Color', col(sc,:), 'LineWidth', 1.5, ...
                        'MarkerSize', 5, 'MarkerFaceColor', 'w');
                case 'EVM'
                    plot(r.EbN0_dB, r.EVM, [mk{sc} '-'], 'Color', col(sc,:), 'LineWidth', 1.5, ...
                        'MarkerSize', 5, 'MarkerFaceColor', 'w');
                otherwise
                    errorbar(r.EbN0_dB, r.Capacity, r.Capacity_CI, [mk{sc} '-'], 'Color', col(sc,:), ...
                        'LineWidth', 1.5, 'MarkerSize', 5, 'MarkerFaceColor', 'w');
            end
            leg{end+1} = scenarios(sc).short_name; %#ok<AGROW>
        end
        switch met(1:3)
            case 'BER'
                theory_c = theory_ber(mode, 'RAYL', linspace(x_lim(1), x_lim(2), 100), 1);
                semilogy(linspace(x_lim(1), x_lim(2), 100), theory_c, 'k:', 'LineWidth', 1.2);
                leg{end+1} = ['SISO Rayleigh (teoria)'];
                set(gca, 'YScale', 'log'); ylim([1e-6 1]);
                ylabel('BER');
            case 'EVM'
                if strcmp(mode, 'QPSK'), lim = thr.qpsk; nm = 'QPSK'; else, lim = thr.qam16; nm = '16-QAM'; end
                plot(x_lim, [lim lim], 'k--', 'LineWidth', 1.1);
                leg{end+1} = sprintf('Limiar 5G %s (%.1f%%)', nm, lim);
                ylim([0 60]); ylabel('EVM medio por slot (%)');
            otherwise
                ylabel('Capacidade de soma (bits/s/Hz)');
        end
        xlim(x_lim);
        xlabel('E_b/N_0 (dB)');
        title(precoders{p});
        if p == 1, legend(leg, 'Location', 'best', 'FontSize', 7); end
        hold off;
    end
    print(f, fullfile(fig_dir, sprintf('%s_Comp_%s.png', prefix, met)), '-dpng', '-r200');
    if batch, close(f); end
end
end

function r = pick(res, prec, mode)
r = [];
for i = 1:numel(res)
    if strcmp(res{i}.config.precoder, prec) && strcmp(res{i}.config.mode, mode)
        r = res{i}; return;
    end
end
end