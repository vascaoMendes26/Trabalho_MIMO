function plot_interference(runs, scenarios, error_variances, fig_dir)
% PLOT_INTERFERENCE  SIR e SINR (Eb/N0 = 10 dB, QPSK) vs variancia do erro de
%                    estimacao, por tecnica e por cenario (Fase 2).
%
%   SIR  = P_sig / P_int   (sem ruido: piso de interferencia entre utilizadores,
%                           limitado a 60 dB = piso numerico da CSI perfeita)
%   SINR = P_sig / (P_int + sigma_n^2)   a Eb/N0 = 10 dB

    if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end
    batch = ~usejava('desktop') || ~isequal(getappdata(0, 'mimo_show_figs'), true);
    mk = {'o-', 's--', 'd-.'};
    precs = unique({runs.precoder}, 'stable');
    col = lines(numel(precs));
    ns = numel(scenarios);

    f = figure('Name', 'Fase2 SIR e SINR vs erro de estimacao', 'NumberTitle', 'off', 'Color', 'w', ...
        'Position', [100 100 1100 700]);
    if batch, set(f, 'Visible', 'off'); end
    xv = error_variances; xv(xv == 0) = 1e-4;          % para eixo logaritmico
    for sc = 1:ns
        for row = 1:2
            subplot(2, ns, (row-1)*ns + sc); hold on; grid on;
            for p = 1:numel(precs)
                q = find([runs.sc] == sc & strcmp({runs.precoder}, precs{p}) & strcmp({runs.mode}, 'QPSK'), 1);
                if isempty(q), continue; end
                y = zeros(1, numel(xv));
                for v = 1:numel(xv)
                    r = runs(q).results{v}; i10 = find(r.EbN0_dB == 10, 1);
                    if row == 1, y(v) = min(r.SIR_dB(i10), 60); else, y(v) = r.SINR_dB(i10); end
                end
                semilogx(xv, y, mk{mod(p-1, 3)+1}, 'Color', col(p,:), 'LineWidth', 1.6, ...
                    'MarkerSize', 6, 'MarkerFaceColor', 'w');
            end
            set(gca, 'XScale', 'log');
            xlabel('\sigma_e^2  (0 representado em 10^{-4})');
            if row == 1, ylabel('SIR (dB)'); else, ylabel('SINR @ E_b/N_0 = 10 dB (dB)'); end
            title(scenarios(sc).short_name, 'FontSize', 9, 'Interpreter', 'none');
            if sc == 1 && row == 1, legend(precs, 'Location', 'southwest', 'FontSize', 8); end
            hold off;
        end
    end
    print(f, fullfile(fig_dir, 'Fase2_SIR_SINR_vs_Erro.png'), '-dpng', '-r200');
    if batch, close(f); end
end
