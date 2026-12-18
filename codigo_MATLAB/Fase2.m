%% ========================================================================
%  FASE 2 - Multiplexagem espacial com estimativa IMPERFEITA do canal
%  Sistemas MIMO 2026/2027 - Prof. Paulo Montezuma (FCT NOVA)
%
%  Resultados: BER vs Eb/N0 (Rayleigh), EVM vs limiares 5G e analise da
%  interferencia entre utilizadores (SIR/SINR) para cada tecnica.
%
%  PREMISSAS (devem constar no relatorio):
%   1. Modelo de erro: H_est = H + E, E ~ CN(0, sigma_e^2) i.i.d. e independente
%      de H; sigma_e^2 e absoluto (a variancia do canal e 1), logo a SNR de
%      estimacao e 1/sigma_e^2 (0.001 -> 30 dB ... 0.2 -> 7 dB).
%   2. O precodificador W e o combinador Uk sao calculados com H_est.
%   3. O sinal propaga-se pelo canal REAL: y = H*W*x + n.
%   4. O recetor equaliza com o ganho efetivo ESTIMADO g_eff (obtido de H_est),
%      porque nao conhece o canal real (equivale a dividir por H_est).
%   5. SIR  = P_sig/P_int (sem ruido) ; SINR = P_sig/(P_int + sigma_n^2), ambos
%      sobre o canal real (stream_powers.m), medias por stream e por slot.
%   6. Restantes premissas iguais as da Fase 1 (Es=1, trace(W*W')=K*Nr, paragem
%      por 'target_errors' ou NSlot, semente comum).
%
%  COMO CORRER
%    >> Fase2                       (definicoes de producao)
%    >> QUICK = true; Fase2         (teste rapido)
%    >> NSlot_MIMO = 10000; NSlot_massive = 150; Fase2   (personalizar)
% =========================================================================
clearvars -except QUICK NSlot_MIMO NSlot_massive SHOW_FIGS EBN0; clc; close all;
fprintf('=====================================================\n');
fprintf('  FASE 2: Estimativa Imperfeita de Canal (MIMO & Massive MIMO)\n');
fprintf('=====================================================\n\n');

this_dir = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end
fig_dir  = fullfile(this_dir, 'figures');
if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end

%% ---- Parametros ----
EbN0_dB   = -4:2:20;                % omissao; para outra gama: EBN0 = -10:2:40; antes de correr
if exist('EBN0', 'var') && ~isempty(EBN0), EbN0_dB = EBN0; end
Nc        = 1;
channel   = 'RAYL';
modes     = {'QPSK', '16QAM'};
precoders = {'ZF', 'SVD', 'MMSE'};
seed      = 2026;
error_variances = [0, 0.001, 0.01, 0.05, 0.1, 0.2];
var_labels = {'perfeita', 'se2=0.001', 'se2=0.01', 'se2=0.05', 'se2=0.1', 'se2=0.2'};

if ~exist('QUICK', 'var') || isempty(QUICK), QUICK = false; end
if ~exist('SHOW_FIGS', 'var') || isempty(SHOW_FIGS), SHOW_FIGS = false; end
setappdata(0, 'mimo_show_figs', logical(SHOW_FIGS));   % false: so grava PNG, nao abre janelas
if QUICK
    def_mimo = 60;   def_massive = 5;   target_errors = 100; min_slots = 5;
else
    def_mimo = 5000; def_massive = 100; target_errors = 300; min_slots = 200;
end
if ~exist('NSlot_MIMO', 'var')    || isempty(NSlot_MIMO),    NSlot_MIMO    = def_mimo;    end
if ~exist('NSlot_massive', 'var') || isempty(NSlot_massive), NSlot_massive = def_massive; end

%% ---- Cenarios ----
scenarios = struct('name', {}, 'short_name', {}, 'Mt', {}, 'K', {}, 'Nr', {}, 'NSlot', {});
scenarios(1) = struct('name', 'Cenario 1a: MIMO Mt=16, K=16, Nr=1',            'short_name', 'Cenario 1a (16x16, Nr=1)',  'Mt', 16,  'K', 16,  'Nr', 1, 'NSlot', NSlot_MIMO);
scenarios(2) = struct('name', 'Cenario 1b: MIMO Mt=16, K=2, Nr=8',             'short_name', 'Cenario 1b (16x16, Nr=8)',  'Mt', 16,  'K', 2,   'Nr', 8, 'NSlot', NSlot_MIMO);
scenarios(3) = struct('name', 'Cenario 2a: Massive MIMO Mt=512, K=512, Nr=1',  'short_name', 'Cenario 2a (512x512, Nr=1)', 'Mt', 512, 'K', 512, 'Nr', 1, 'NSlot', NSlot_massive);
scenarios(4) = struct('name', 'Cenario 2b: Massive MIMO Mt=512, K=64, Nr=8',   'short_name', 'Cenario 2b (512x512, Nr=8)', 'Mt', 512, 'K', 64,  'Nr', 8, 'NSlot', NSlot_massive);

quick_txt = '';
if QUICK, quick_txt = '  [MODO RAPIDO]'; end
fprintf('Slots maximos: MIMO = %d | Massive MIMO = %d | erros alvo = %d | semente = %d%s\n', ...
    NSlot_MIMO, NSlot_massive, target_errors, seed, quick_txt);

%% ---- Simulacao principal: varrimento de Eb/N0 e de sigma_e^2 ----
runs = struct('sc', {}, 'precoder', {}, 'mode', {}, 'results', {});
t_start = tic;

for sc = 1:numel(scenarios)
    s = scenarios(sc);
    fprintf('\n>>> %s (NSlot max = %d)\n', s.name, s.NSlot);
    for p = 1:numel(precoders)
        for m = 1:numel(modes)
            res = cell(1, numel(error_variances));
            for v = 1:numel(error_variances)
                cfg = struct('Mt', s.Mt, 'K', s.K, 'Nr', s.Nr, 'Nc', Nc, ...
                    'mode', modes{m}, 'precoder', precoders{p}, 'channel_type', channel, ...
                    'EbN0_dB', EbN0_dB, 'NSlot', s.NSlot, 'chan_err_var', error_variances(v), ...
                    'target_errors', target_errors, 'min_slots', min_slots, 'seed', seed, ...
                    'compute_wf', (v == 1 && m == 1), ...   % limite cooperativo so no caso perfeito
                    'label', sprintf('%s %s %s', precoders{p}, modes{m}, var_labels{v}));
                res{v} = run_simulation(cfg);
            end
            runs(end+1) = struct('sc', sc, 'precoder', precoders{p}, 'mode', modes{m}, 'results', {res}); %#ok<SAGROW>

            plot_results(res, sprintf('Fase2_%s_%s_%s', s.short_name, precoders{p}, modes{m}), fig_dir, ...
                struct('theory', true));
        end
    end
end

%% ---- Interferencia entre utilizadores ----
plot_interference(runs, scenarios, error_variances, fig_dir);

%% ---- Tabelas ----
make_tables_phase2(runs, scenarios, error_variances, fig_dir);

%% ---- Guardar ----
meta = struct('date', datestr(now), 'seed', seed, 'EbN0_dB', EbN0_dB, 'target_errors', target_errors, ...
              'min_slots', min_slots, 'NSlot_MIMO', NSlot_MIMO, 'NSlot_massive', NSlot_massive, ...
              'total_time_s', toc(t_start)); %#ok<NASGU>
save(fullfile(this_dir, 'Fase2_results.mat'), 'runs', 'scenarios', 'error_variances', 'meta');
fprintf('\n=== FASE 2 CONCLUIDA em %.1f min ===\n', toc(t_start) / 60);
fprintf('Resultados: %s | Figuras e tabelas: %s\n', fullfile(this_dir, 'Fase2_results.mat'), fig_dir);