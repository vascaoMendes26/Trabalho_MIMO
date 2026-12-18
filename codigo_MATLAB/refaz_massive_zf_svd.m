%% refaz_massive_zf_svd.m
% Refaz ZF e SVD (QPSK e 16QAM) nos cenarios 2a e 2b da Fase 1 com um numero
% FIXO de slots em TODOS os pontos de Eb/N0 (min_slots = NSlot).
%
% Motivo: em 512x512 os erros de um slot estao fortemente correlacionados (os
% 512 streams partilham o mesmo canal; um lambda_min pequeno degrada-os todos).
% Parar aos 300 erros pode entao basear a BER em 1-2 slots maus, e os pontos
% entre 8 e 18 dB usaram so os mesmos 200 canais. Resultado na corrida longa:
% BD em 2a (que tem de dar exatamente SISO Rayleigh) saiu 0,5-0,8x a teoria.
%
% A capacidade continua a usar os mesmos 200 slots (cap_slots), por isso as
% tabelas de capacidade nao mudam. Faz copia de seguranca do .mat antes.
% Correr DEPOIS de o correr_tudo acabar, na mesma pasta.

clearvars; clc; close all;
NSLOT_FIX = 10000;                       % slots fixos por ponto de Eb/N0

this_dir = fileparts(mfilename('fullpath')); if isempty(this_dir), this_dir = pwd; end
fig_dir  = fullfile(this_dir, 'figures');
diary(fullfile(this_dir, sprintf('refaz_massive_%s.txt', datestr(now,'yyyymmdd_HHMM'))));

copyfile(fullfile(this_dir,'Fase1_results.mat'), fullfile(this_dir,'Fase1_results_antes_refaz.mat'));
S = load(fullfile(this_dir,'Fase1_results.mat'));
all_results = S.all_results; scenarios = S.scenarios;
complexity_data = S.complexity_data; meta = S.meta;
EbN0_dB   = meta.EbN0_dB;
precoders = {'ZF','SVD','MMSE'};
setappdata(0, 'mimo_show_figs', false);
t0 = tic;

for sc = [3 4]
    s = scenarios(sc);
    fprintf('\n>>> %s : ZF/SVD com %d slots fixos\n', s.name, NSLOT_FIX);
    for p = {'ZF','SVD'}
        for m = {'QPSK','16QAM'}
            lab = sprintf('%s %s', p{1}, m{1});
            cfg = struct('Mt', s.Mt, 'K', s.K, 'Nr', s.Nr, 'Nc', 1, ...
                'mode', m{1}, 'precoder', p{1}, 'channel_type', 'RAYL', ...
                'EbN0_dB', EbN0_dB, 'NSlot', NSLOT_FIX, 'chan_err_var', 0, ...
                'target_errors', meta.target_errors, 'min_slots', NSLOT_FIX, ...
                'cap_slots', meta.min_slots, 'seed', meta.seed, 'label', lab);
            r = run_simulation(cfg);
            idx = find(cellfun(@(x) strcmp(strtrim(x.label), lab), all_results{sc}));
            assert(numel(idx) == 1, 'Nao encontrei %s no cenario %d', lab, sc);
            all_results{sc}{idx} = r;
        end
    end
    plot_results(all_results{sc}, ['Fase1_' s.short_name], fig_dir, struct('dedupe_capacity', true));
end

plot_comparison(all_results, scenarios, precoders, EbN0_dB, fig_dir, 'Fase1');
make_tables_phase1(all_results, scenarios, fig_dir);

meta.nota_refaz = sprintf('ZF/SVD em 2a e 2b refeitos com %d slots fixos (%s)', NSLOT_FIX, datestr(now));
save(fullfile(this_dir,'Fase1_results.mat'), 'all_results', 'complexity_data', 'scenarios', 'meta');
fprintf('\n=== REFAZ CONCLUIDO em %.1f min ===\n', toc(t0)/60);
diary off;
