function make_tables_phase2(runs, scenarios, error_variances, out_dir)
% MAKE_TABLES_PHASE2  Tabelas resumo da Fase 2 (consola + LaTeX + CSV).
%
%   make_tables_phase2(runs, scenarios, error_variances, out_dir)
%
%   runs(i): .sc (indice do cenario), .precoder, .mode, .results (cell, 1 por variancia)
%
%   Para cada cenario e tecnica, em funcao da variancia do erro de estimacao:
%     A) BER a 10 e 20 dB
%     B) EVM medio (%) a 20 dB (marcado com * se cumpre o limiar 5G da modulacao)
%     C) SIR (dB, sem ruido; teto de 60 dB = piso numerico) e SINR a 10 dB
%     D) Capacidade de soma a 20 dB
%   Ficheiros: <out_dir>/tabelas_fase2.tex e tabelas_fase2.csv

    if ~exist(out_dir, 'dir'), mkdir(out_dir); end
    thr = evm_thresholds();
    fid_tex = fopen(fullfile(out_dir, 'tabelas_fase2.tex'), 'w');
    fid_csv = fopen(fullfile(out_dir, 'tabelas_fase2.csv'), 'w');
    fprintf(fid_csv, 'cenario;precodificador;modulacao;sigma_e2;metrica;valor\n');
    nv = numel(error_variances);
    hdr_c = arrayfun(@(v) sprintf('%.3g', v), error_variances, 'UniformOutput', false);
    hdr = sprintf('%10s', hdr_c{:});

    for sc = 1:numel(scenarios)
        name = scenarios(sc).short_name;
        fprintf('\n=== %s ===\n', scenarios(sc).name);
        fprintf(fid_tex, '\n%% ---- %s ----\n', name);
        idx = find([runs.sc] == sc);

        tbl = {'BER @ 10 dB', 'BER @ 20 dB', 'EVM medio (%) @ 20 dB', 'SIR (dB)', 'SINR @ 10 dB (dB)', 'Capacidade @ 20 dB'};
        for t = 1:numel(tbl)
            fprintf('\n[%s]  (sigma_e^2 = %s)\n', tbl{t}, strtrim(hdr));
            fprintf(fid_tex, '\\begin{tabular}{ll%s}\\hline\n%s & Mod. & %s \\\\\\hline\n', repmat('c', 1, nv), strrep(tbl{t}, '%', '\%'), ...
                strjoin(arrayfun(@(v) sprintf('$%.3g$', v), error_variances, 'UniformOutput', false), ' & '));
            for q = idx
                run = runs(q);
                % SIR/SINR/capacidade nao dependem da modulacao: so QPSK
                if t >= 4 && strcmp(run.mode, '16QAM'), continue; end
                vals = zeros(1, nv); marks = repmat({''}, 1, nv);
                for v = 1:nv
                    r = run.results{v};
                    i10 = find(r.EbN0_dB == 10, 1); i20 = find(r.EbN0_dB == 20, 1);
                    switch t
                        case 1, vals(v) = r.BER(i10);
                        case 2, vals(v) = r.BER(i20);
                        case 3
                            vals(v) = r.EVM(i20);
                            if strcmp(run.mode, 'QPSK'), lim = thr.qpsk; else, lim = thr.qam16; end
                            if vals(v) <= lim, marks{v} = '*'; end
                        case 4, vals(v) = min(r.SIR_dB(i10), 60);
                        case 5, vals(v) = r.SINR_dB(i10);
                        case 6, vals(v) = r.Capacity(i20);
                    end
                    fprintf(fid_csv, '%s;%s;%s;%g;%s;%g\n', name, run.precoder, run.mode, ...
                        error_variances(v), tbl{t}, vals(v));
                end
                if t <= 2
                    cells = arrayfun(@(x) sprintf('%.2e', x), vals, 'UniformOutput', false);
                else
                    cells = arrayfun(@(x, m) sprintf('%.2f%s', x, m{1}), vals, marks, 'UniformOutput', false);
                end
                fprintf('%-6s %-6s | %s\n', run.precoder, run.mode, sprintf('%10s', cells{:}));
                fprintf(fid_tex, '%s & %s & %s \\\\\n', run.precoder, run.mode, strjoin(cells, ' & '));
            end
            fprintf(fid_tex, '\\hline\\end{tabular}\n\n');
        end
    end
    fclose(fid_tex); fclose(fid_csv);
    fprintf('\nTabelas escritas em %s\n', out_dir);
end
