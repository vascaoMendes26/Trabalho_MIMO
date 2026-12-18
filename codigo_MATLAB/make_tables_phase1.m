function make_tables_phase1(all_results, scenarios, out_dir)
% MAKE_TABLES_PHASE1  Tabelas resumo da Fase 1 (consola + LaTeX + CSV).
%
%   make_tables_phase1(all_results, scenarios, out_dir)
%
%   Tabelas geradas (um bloco por cenario):
%     A) Eb/N0 necessario (dB) para BER = 1e-2 e 1e-3 (interpolacao em log10(BER))
%     B) EVM medio (%) a 10 e 20 dB, fracao de slots dentro do limiar 5G e
%        Eb/N0 a partir do qual o EVM medio cumpre o limiar 5G
%     C) Capacidade de soma (bits/s/Hz) a 0, 10 e 20 dB, com IC 95 %, capacidade
%        com water-filling nos streams e limite cooperativo
%   Ficheiros: <out_dir>/tabelas_fase1.tex e tabelas_fase1.csv

    if ~exist(out_dir, 'dir'), mkdir(out_dir); end
    thr = evm_thresholds();
    fid_tex = fopen(fullfile(out_dir, 'tabelas_fase1.tex'), 'w');
    fid_csv = fopen(fullfile(out_dir, 'tabelas_fase1.csv'), 'w');
    fprintf(fid_csv, 'cenario;precodificador;modulacao;metrica;valor\n');

    precs = {'ZF', 'SVD', 'MMSE'};
    modes = {'QPSK', '16QAM'};
    ebn0_sel = [0 10 20];

    for sc = 1:numel(all_results)
        res = all_results{sc};
        name = scenarios(sc).short_name;
        fprintf('\n=== %s ===\n', scenarios(sc).name);
        fprintf(fid_tex, '\n%% ---- %s ----\n', name);

        % ---------------- A) Eb/N0 para BER alvo ----------------
        fprintf('\n[A] Eb/N0 (dB) necessario para BER alvo\n');
        fprintf('%-8s %-7s | %12s %12s | %14s\n', 'Tecnica', 'Mod', 'BER=1e-2', 'BER=1e-3', 'BER@20dB');
        fprintf(fid_tex, '\\begin{tabular}{llccc}\\hline\nTécnica & Mod. & $E_b/N_0$ p/ BER=$10^{-2}$ & p/ BER=$10^{-3}$ & BER @ 20 dB \\\\\\hline\n');
        for m = 1:numel(modes)
            for p = 1:numel(precs)
                r = find_res(res, precs{p}, modes{m});
                if isempty(r), continue; end
                x2 = crossing_point(r.EbN0_dB, r.BER, 1e-2, true);
                x3 = crossing_point(r.EbN0_dB, r.BER, 1e-3, true);
                i20 = find(r.EbN0_dB == 20, 1);
                b20 = r.BER(i20); n20 = r.Nerr(i20);
                fprintf('%-8s %-7s | %12s %12s | %14s\n', precs{p}, modes{m}, ...
                    fmt_x(x2, r.EbN0_dB(1)), fmt_x(x3, r.EbN0_dB(1)), fmt_ber(b20, n20, r.Nbits(i20)));
                fprintf(fid_tex, '%s & %s & %s & %s & %s \\\\\n', precs{p}, modes{m}, ...
                    fmt_x(x2, r.EbN0_dB(1)), fmt_x(x3, r.EbN0_dB(1)), fmt_ber(b20, n20, r.Nbits(i20)));
                fprintf(fid_csv, '%s;%s;%s;EbN0_BER1e-2;%g\n%s;%s;%s;EbN0_BER1e-3;%g\n', ...
                    name, precs{p}, modes{m}, x2, name, precs{p}, modes{m}, x3);
            end
        end
        fprintf(fid_tex, '\\hline\\end{tabular}\n\n');

        % ---------------- B) EVM ----------------
        fprintf('\n[B] EVM medio por slot (%%) | P(EVM<=limiar) | Eb/N0 (dB) em que EVM medio <= limiar\n');
        fprintf('%-8s %-7s | %9s %9s | %9s %9s | %12s\n', 'Tecnica', 'Mod', 'EVM@10', 'EVM@20', ...
            'P_ok@10', 'P_ok@20', 'Eb/N0(lim.)');
        fprintf(fid_tex, '\\begin{tabular}{llcccccc}\\hline\nTécnica & Mod. & EVM@10dB & EVM@20dB & $P_{ok}$@10dB & $P_{ok}$@20dB & limiar & $E_b/N_0$ p/ EVM$\\leq$limiar \\\\\\hline\n');
        for m = 1:numel(modes)
            if strcmp(modes{m}, 'QPSK'), lim = thr.qpsk; else, lim = thr.qam16; end
            for p = 1:numel(precs)
                r = find_res(res, precs{p}, modes{m});
                if isempty(r), continue; end
                i10 = find(r.EbN0_dB == 10, 1); i20 = find(r.EbN0_dB == 20, 1);
                xl = crossing_point(r.EbN0_dB, r.EVM, lim, false);
                fprintf('%-8s %-7s | %8.2f%% %8.2f%% | %8.1f%% %8.1f%% | %12s\n', precs{p}, modes{m}, ...
                    r.EVM(i10), r.EVM(i20), 100*r.EVM_ok(i10), 100*r.EVM_ok(i20), fmt_x(xl, r.EbN0_dB(1)));
                fprintf(fid_tex, '%s & %s & %.2f\\%% & %.2f\\%% & %.1f\\%% & %.1f\\%% & %.1f\\%% & %s \\\\\n', ...
                    precs{p}, modes{m}, r.EVM(i10), r.EVM(i20), 100*r.EVM_ok(i10), 100*r.EVM_ok(i20), lim, fmt_x(xl, r.EbN0_dB(1)));
                fprintf(fid_csv, '%s;%s;%s;EVM_10dB;%g\n%s;%s;%s;EVM_20dB;%g\n%s;%s;%s;EbN0_EVM_limiar;%g\n', ...
                    name, precs{p}, modes{m}, r.EVM(i10), name, precs{p}, modes{m}, r.EVM(i20), ...
                    name, precs{p}, modes{m}, xl);
            end
        end
        fprintf(fid_tex, '\\hline\\end{tabular}\n\n');

        % ---------------- C) Capacidade ----------------
        fprintf('\n[C] Capacidade de soma (bits/s/Hz)\n');
        hdr_c = arrayfun(@(e) sprintf('Eb/N0=%d dB', e), ebn0_sel, 'UniformOutput', false);
        fprintf('%-26s | %s\n', 'Esquema', sprintf('%18s', hdr_c{:}));
        fprintf(fid_tex, '\\begin{tabular}{lccc}\\hline\nEsquema & 0 dB & 10 dB & 20 dB \\\\\\hline\n');
        rows = {};
        for p = 1:numel(precs)
            r = find_res(res, precs{p}, 'QPSK');
            if isempty(r), continue; end
            rows(end+1, :) = {[precs{p} ' (potencia igual)'], r, 'Capacity'}; %#ok<AGROW>
            if any(~isnan(r.Capacity_PA))
                rows(end+1, :) = {[precs{p} ' + water-filling'], r, 'Capacity_PA'}; %#ok<AGROW>
            end
        end
        r0 = find_res(res, 'ZF', 'QPSK');
        rows(end+1, :) = {'Limite cooperativo (SVD de H)', r0, 'Capacity_WF'};
        for q = 1:size(rows, 1)
            r = rows{q, 2}; fld = rows{q, 3};
            vals = zeros(1, 3); cis = zeros(1, 3);
            for e = 1:3
                ie = find(r.EbN0_dB == ebn0_sel(e), 1);
                tmp_values = r.(fld);
                vals(e) = tmp_values(ie);
                if strcmp(fld, 'Capacity'), cis(e) = r.Capacity_CI(ie); end
            end
            if strcmp(fld, 'Capacity')
                fprintf('%-26s | %s\n', rows{q, 1}, sprintf('%10.1f +-%5.1f  ', [vals; cis]));
                fprintf(fid_tex, '%s & %.1f $\\pm$ %.1f & %.1f $\\pm$ %.1f & %.1f $\\pm$ %.1f \\\\\n', ...
                    rows{q, 1}, [vals; cis]);
            else
                % Water-filling e limite cooperativo: IC nao calculado
                fprintf('%-26s | %s\n', rows{q, 1}, sprintf('%10.1f          ', vals));
                fprintf(fid_tex, '%s & %.1f & %.1f & %.1f \\\\\n', rows{q, 1}, vals);
            end
            for e = 1:3
                fprintf(fid_csv, '%s;%s;-;Capacidade_%ddB;%g\n', name, rows{q, 1}, ebn0_sel(e), vals(e));
            end
        end
        fprintf(fid_tex, '\\hline\\end{tabular}\n\n');
    end
    fclose(fid_tex); fclose(fid_csv);
    fprintf('\nTabelas escritas em %s\n', out_dir);
end

function r = find_res(res, prec, mode)
    r = [];
    for i = 1:numel(res)
        if strcmp(res{i}.config.precoder, prec) && strcmp(res{i}.config.mode, mode)
            r = res{i}; return;
        end
    end
end

function s = fmt_x(x, xmin)
    % '>20' se nunca cumpre; '<=xmin' se ja cumpre no primeiro ponto simulado
    if isnan(x)
        s = '>20';
    elseif nargin > 1 && x <= xmin
        s = sprintf('<=%.0f', xmin);
    else
        s = sprintf('%.1f', x);
    end
end

function s = fmt_ber(b, nerr, nbits)
    if nerr == 0, s = sprintf('<%.1e', 3 / nbits); else, s = sprintf('%.2e', b); end
end