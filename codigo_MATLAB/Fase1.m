%% ========================================================================
%  FASE 1 - Multiplexagem espacial com estimativa PERFEITA do canal
%  Sistemas MIMO 2026/2027 - Prof. Paulo Montezuma (FCT NOVA)
%
%  Tecnicas: ZF, SVD (Block Diagonalization) e MMSE (extra, objetivo do enunciado)
%  Cenarios: 1a (Mt=16,K=16,Nr=1) | 1b (Mt=16,K=2,Nr=8)
%            2a (Mt=512,K=512,Nr=1) | 2b (Mt=512,K=64,Nr=8)
%
%  Resultados: capacidades atingiveis, EVM vs limiares 5G, BER vs SNR e
%  complexidade (ver complexity_analysis.m).
%
%  PREMISSAS (devem constar no relatorio):
%   1. OFDM com equalizacao de 1 tap no dominio da frequencia: cada subportadora
%      e um canal plano independente (Nc = 1 equivale a uma subportadora tipica).
%   2. Canal de Rayleigh i.i.d. CN(0,1), novo em cada slot. Estimativa perfeita.
%   3. Es = 1 (QAM de potencia media unitaria), Es/N0 = log2(M)*Eb/N0,
%      sigma_n^2 = N0 = 1/(Es/N0). Eb/N0 e o da TRANSMISSAO.
%   4. Potencia total transmitida normalizada: trace(W*W') = K*Nr (1 por stream).
%   5. Recetor: combinador local Uk' (so SVD/BD) e equalizacao de 1 tap
%      dividindo pelo ganho efetivo g_eff do stream.
%   6. EVM por slot (3GPP), reportando media, mediana e percentil 90; limiares
%      5G: 17.5 % (QPSK), 12.5 % (16-QAM) [TS 38.104].
%   7. Capacidade de soma = sum log2(1+SINR) com interferencia como ruido;
%      referencias: water-filling sobre os streams do precodificador e limite
%      cooperativo (SVD de H).
%   8. Paragem: por ponto de Eb/N0, quando se atingem 'target_errors' erros de
%      bit (com minimo de 'min_slots' slots) ou NSlot slots, o que ocorrer
%      primeiro. Mesma semente em todas as simulacoes (numeros aleatorios comuns).
%
%  COMO CORRER
%    >> Fase1                       (definicoes de producao, ver abaixo)
%    >> QUICK = true; Fase1         (teste rapido, poucos minutos)
%    >> NSlot_MIMO = 50000; NSlot_massive = 500; Fase1   (personalizar)
%  As variaveis NSlot_* e QUICK so sao lidas se existirem no workspace.
% =========================================================================
clearvars -except QUICK NSlot_MIMO NSlot_massive SHOW_FIGS EBN0; clc; close all;
fprintf('=====================================================\n');
fprintf('  FASE 1: Estimativa Perfeita de Canal (MIMO & Massive MIMO)\n');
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
chan_err  = 0;                      % estimativa perfeita
modes     = {'QPSK', '16QAM'};
precoders = {'ZF', 'SVD', 'MMSE'};
seed      = 2026;

if ~exist('QUICK', 'var') || isempty(QUICK), QUICK = false; end
if ~exist('SHOW_FIGS', 'var') || isempty(SHOW_FIGS), SHOW_FIGS = false; end
setappdata(0, 'mimo_show_figs', logical(SHOW_FIGS));   % false: so grava PNG, nao abre janelas
if QUICK
    def_mimo = 100;  def_massive = 8;   target_errors = 100; min_slots = 5;
else
    def_mimo = 20000; def_massive = 300; target_errors = 300; min_slots = 200;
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

%% ---- Simulacao principal ----
all_results     = cell(numel(scenarios), 1);
complexity_data = struct('scenario', {}, 'short_name', {}, 'precoder', {}, 'mode', {}, ...
                         'Mt', {}, 'K', {}, 'Nr', {}, 'time_total', {}, 'time_per_slot', {});
t_start = tic;

for sc = 1:numel(scenarios)
    s = scenarios(sc);
    fprintf('\n>>> %s (NSlot max = %d)\n', s.name, s.NSlot);
    sc_results = {};
    for p = 1:numel(precoders)
        for m = 1:numel(modes)
            cfg = struct('Mt', s.Mt, 'K', s.K, 'Nr', s.Nr, 'Nc', Nc, ...
                'mode', modes{m}, 'precoder', precoders{p}, 'channel_type', channel, ...
                'EbN0_dB', EbN0_dB, 'NSlot', s.NSlot, 'chan_err_var', chan_err, ...
                'target_errors', target_errors, 'min_slots', min_slots, 'seed', seed, ...
                'label', sprintf('%s %s', precoders{p}, modes{m}));
            r = run_simulation(cfg);
            sc_results{end+1} = r; %#ok<SAGROW>

            ce = struct('scenario', s.name, 'short_name', s.short_name, ...
                'precoder', precoders{p}, 'mode', modes{m}, 'Mt', s.Mt, 'K', s.K, 'Nr', s.Nr, ...
                'time_total', r.elapsed_time, ...
                'time_per_slot', 1000 * r.elapsed_time / max(r.NSlotUsed));   % ms por slot (todos os Eb/N0)
            complexity_data(end+1) = ce; %#ok<SAGROW>
        end
    end
    all_results{sc} = sc_results;
    plot_results(sc_results, ['Fase1_' s.short_name], fig_dir, struct('dedupe_capacity', true));
end

%% ---- Graficos comparativos entre cenarios ----
plot_comparison(all_results, scenarios, precoders, EbN0_dB, fig_dir, 'Fase1');

%% ---- Tabelas e tempos ----
make_tables_phase1(all_results, scenarios, fig_dir);

fprintf('\n=== TEMPO DE EXECUCAO DA SIMULACAO (indicativo; depende da maquina) ===\n');
fprintf('%-28s | %-6s | %-6s | %11s | %14s\n', 'Cenario', 'Precod', 'Mod', 'Tempo total', 'ms por slot');
for i = 1:numel(complexity_data)
    ce = complexity_data(i);
    fprintf('%-28s | %-6s | %-6s | %9.1f s | %12.3f\n', ce.short_name, ce.precoder, ce.mode, ce.time_total, ce.time_per_slot);
end

%% ---- Guardar ----
meta = struct('date', datestr(now), 'seed', seed, 'EbN0_dB', EbN0_dB, 'target_errors', target_errors, ...
              'min_slots', min_slots, 'NSlot_MIMO', NSlot_MIMO, 'NSlot_massive', NSlot_massive, ...
              'total_time_s', toc(t_start)); %#ok<NASGU>
save(fullfile(this_dir, 'Fase1_results.mat'), 'all_results', 'complexity_data', 'scenarios', 'meta');
fprintf('\n=== FASE 1 CONCLUIDA em %.1f min ===\n', toc(t_start) / 60);
fprintf('Resultados: %s | Figuras e tabelas: %s\n', fullfile(this_dir, 'Fase1_results.mat'), fig_dir);