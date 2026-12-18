%% ========================================================================
%  ANALISE DE COMPLEXIDADE COMPUTACIONAL - ZF vs SVD/BD (vs MMSE)
%  Sistemas MIMO 2026/2027 - Prof. Paulo Montezuma (FCT NOVA)
%
%  1) Tempo de execucao empirico (mediana de varias execucoes, por canal)
%  2) Numero teorico de FLOPs reais (Golub & Van Loan, "Matrix Computations")
%
%  Convencao de contagem (FLOPs reais): multiplicacao complexa = 6, soma
%  complexa = 2; produto matricial complexo (m x n)(n x p) = 8*m*n*p.
%  Os valores sao ORDENS DE GRANDEZA (termos dominantes): servem para comparar
%  tecnicas e escalar com Mt, Mr, Nr, nao para prever tempos exatos.
%
%  ZF (implementado por QR economico de H' e resolucao triangular):
%      QR complexa de H'                        ~8*Mt*Mr^2 - (8/3)*Mr^3
%      Resolucao triangular Q/R'                ~4*Mt*Mr^2
%      => ~12*Mt*Mr^2 - (8/3)*Mr^3
%  MMSE (Gram H*H' + fatorizacao/solucao):
%      => ~12*Mr^2*Mt + (8/3)*Mr^3
%  BD rapido (Mt = Mr_total, como implementado em precoder_svd.m):
%      Resolucao H\\I (LU, Mt=Mr)               ~8*Mr^3
%      por utilizador (K vezes):
%         QR economico (Mt x Nr) com Q          16*Mt*Nr^2
%         Hk*Qk                                  8*Mt*Nr^2
%         SVD complexa (Nr x Nr) com U,V         ~84*Nr^3   (4 x 21 Nr^3)
%         Wk = Qk*Vk                             8*Mt*Nr^2
%      => 8*Mr^3 + 32*Mt*Mr*Nr + 84*Mr*Nr^2        (Nr>1)
%      => 8*Mr^3 (+ O(Mr^2))                       (Nr = 1: so solve + normalizacao)
%  BD classico (Spencer et al. 2004): SVD completa de H_outros ((Mr-Nr) x Mt)
%      por utilizador, para obter a base do espaco nulo:
%      K * 4*(4*Mt^2*mo + 8*Mt*mo^2 + 9*mo^3),   mo = Mr - Nr
%  Nota: contagens aproximadas de FLOPs reais para matrizes complexas;
%  servem para comparar ordens de grandeza, nao para prever tempos exatos.
% =========================================================================
clear; clc; close all;
fprintf('=====================================================\n');
fprintf('  ANALISE DE COMPLEXIDADE COMPUTACIONAL: ZF vs SVD/BD vs MMSE\n');
fprintf('=====================================================\n\n');

this_dir = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end
fig_dir = fullfile(this_dir, 'figures');
if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end

configs = struct('name', {'Cenario 1a (Mt=16, K=16, Nr=1)', 'Cenario 1b (Mt=16, K=2, Nr=8)', ...
                          'Cenario 2a (Mt=512, K=512, Nr=1)', 'Cenario 2b (Mt=512, K=64, Nr=8)'}, ...
                 'Mt', {16, 16, 512, 512}, 'K', {16, 2, 512, 64}, 'Nr', {1, 8, 1, 8});
nC = numel(configs);
reps_small = 500;  reps_large = 15;

%% ---- 1) Tempo empirico ----
t_zf = zeros(nC, 1); t_bd = zeros(nC, 1); t_mm = zeros(nC, 1);
fprintf('%-34s | %11s | %11s | %11s | %9s\n', 'Configuracao', 'ZF (ms)', 'SVD/BD (ms)', 'MMSE (ms)', 'BD/ZF');
fprintf('%s\n', repmat('-', 1, 90));
for c = 1:nC
    Mt = configs(c).Mt; K = configs(c).K; Nr = configs(c).Nr; Mr = K * Nr;
    if Mt <= 16, reps = reps_small; else, reps = reps_large; end
    H = (randn(Mr, Mt) + 1j * randn(Mr, Mt)) / sqrt(2);
    precoder_zf(H); precoder_svd(H, K, Nr); precoder_mmse(H, 0.05);     % aquecimento
    t_zf(c) = median_time(@() precoder_zf(H), reps);
    t_bd(c) = median_time(@() precoder_svd(H, K, Nr), reps);
    t_mm(c) = median_time(@() precoder_mmse(H, 0.05), reps);
    fprintf('%-34s | %11.4f | %11.4f | %11.4f | %8.2fx\n', configs(c).name, ...
        1e3*t_zf(c), 1e3*t_bd(c), 1e3*t_mm(c), t_bd(c) / t_zf(c));
end

%% ---- 2) FLOPs teoricos ----
fprintf('\n=== FLOPs REAIS (ordem de grandeza) ===\n');
fprintf('%-34s | %11s | %11s | %11s | %13s | %14s\n', 'Configuracao', 'ZF', 'MMSE', 'BD rapido', 'BD classico', 'classico/rapido');
fprintf('%s\n', repmat('-', 1, 96));
fl_zf = zeros(nC, 1); fl_mm = zeros(nC, 1); fl_bd = zeros(nC, 1); fl_cl = zeros(nC, 1);
for c = 1:nC
    Mt = configs(c).Mt; K = configs(c).K; Nr = configs(c).Nr; Mr = K * Nr;
    fl_zf(c) = 12 * Mt * Mr^2 - (8/3) * Mr^3;
    fl_mm(c) = 12 * Mr^2 * Mt + (8/3) * Mr^3;
    if Nr == 1
        fl_bd(c) = 8 * Mr^3 + 8 * Mr^2;
    else
        fl_bd(c) = 8 * Mr^3 + 32 * Mt * Mr * Nr + 84 * Mr * Nr^2;
    end
    mo = Mr - Nr;
    fl_cl(c) = K * 4 * (4 * Mt^2 * mo + 8 * Mt * mo^2 + 9 * mo^3);
    fprintf('%-34s | %11.2e | %11.2e | %11.2e | %13.2e | %13.1fx\n', configs(c).name, fl_zf(c), fl_mm(c), fl_bd(c), fl_cl(c), fl_cl(c) / fl_bd(c));
end

%% ---- Tabela LaTeX ----
fid = fopen(fullfile(fig_dir, 'tabela_complexidade.tex'), 'w');
fprintf(fid, '\\begin{tabular}{lrrrrrr}\\hline\n');
fprintf(fid, 'Cenário & t ZF [ms] & t BD [ms] & FLOPs ZF & FLOPs MMSE & FLOPs BD rápido & FLOPs BD clássico \\\\\\hline\n');
for c = 1:nC
    fprintf(fid, '%s & %.3f & %.3f & %.1e & %.1e & %.1e & %.1e \\\\\n', configs(c).name, 1e3*t_zf(c), 1e3*t_bd(c), fl_zf(c), fl_mm(c), fl_bd(c), fl_cl(c));
end
fprintf(fid, '\\hline\\end{tabular}\n');
fclose(fid);

%% ---- Graficos ----
batch = ~usejava('desktop');
labels = {'1a', '1b', '2a', '2b'};
f1 = figure('Name', 'Complexidade: tempo', 'NumberTitle', 'off', 'Color', 'w');
if batch, set(f1, 'Visible', 'off'); end
bar([t_zf, t_bd, t_mm] * 1000);
set(gca, 'XTickLabel', labels, 'YScale', 'log'); grid on;
xlabel('Cenario'); ylabel('Tempo de pre-codificacao por canal (ms)');
title('Complexidade empirica (mediana)'); legend({'ZF', 'SVD/BD', 'MMSE'}, 'Location', 'northwest');
print(f1, fullfile(fig_dir, 'Complexidade_Tempo.png'), '-dpng', '-r200');

f2 = figure('Name', 'Complexidade: FLOPs', 'NumberTitle', 'off', 'Color', 'w');
if batch, set(f2, 'Visible', 'off'); end
bar([fl_zf, fl_mm, fl_bd, fl_cl]);
set(gca, 'XTickLabel', labels, 'YScale', 'log'); grid on;
xlabel('Cenario'); ylabel('FLOPs reais (ordem de grandeza)');
title('Complexidade teorica'); legend({'ZF (QR)', 'MMSE (Gram)', 'BD rapido (implementado)', 'BD classico (SVD de H_{outros})'}, 'Location', 'northwest');
print(f2, fullfile(fig_dir, 'Complexidade_FLOPs.png'), '-dpng', '-r200');
if batch, close(f1); close(f2); end

save(fullfile(this_dir, 'Complexity_results.mat'), 'configs', 't_zf', 't_bd', 't_mm', 'fl_zf', 'fl_mm', 'fl_bd', 'fl_cl');
fprintf('\n=== ANALISE DE COMPLEXIDADE CONCLUIDA (figuras e tabela em %s) ===\n', fig_dir);
