%% CORRER_RESTO  Continua a corrida longa a partir do ponto em que parou.
%
%   A Fase 1 ja esta feita (Fase1_results.mat de 09-Dec 02:20). Este script corre:
%     1) refaz_massive_zf_svd   ZF/SVD em 2a e 2b com 10000 slots fixos (1-3 h)
%     2) Fase 2                 EBN0 = -10:2:50, 3e5 slots MIMO, 2000 Massive (~4 h)
%     3) extra_fase2(2)
%     4) extra_fase1(2)         (depois do passo 1, para a figura E usar a Fase 1 corrigida)
%   Cada etapa em try/catch; log em correr_resto_<data>.txt.
%   Antes: desligar suspensao, hibernacao e reinicio automatico do Windows Update.

diary off; clear all; close all; clc; %#ok<CLALL>
setappdata(0, 'ct_t0', now);
setappdata(0, 'ct_log', fullfile(pwd, ['correr_resto_' datestr(now, 'yyyymmdd_HHMM') '.txt']));
setappdata(0, 'ct_status', {});
diary(getappdata(0, 'ct_log'));
fprintf('==== CORRER_RESTO iniciado em %s ====\n', datestr(now));

try
    set(groot, 'defaultFigureColor', 'w', 'defaultAxesColor', 'w', ...
        'defaultAxesXColor', [0.15 0.15 0.15], 'defaultAxesYColor', [0.15 0.15 0.15], ...
        'defaultTextColor', 'k');
catch
end
try
    set(groot, 'defaultFigureTheme', 'light');
catch
end

%% 1) Correcao ZF/SVD massive da Fase 1 (tem log proprio: refaz_massive_<data>.txt)
fprintf('\n#### ETAPA 1/4: refaz_massive_zf_svd (inicio %s) ####\n', datestr(now));
try
    refaz_massive_zf_svd
    diary(getappdata(0, 'ct_log'));
    st = getappdata(0, 'ct_status'); st{end + 1} = 'refaz_massive_zf_svd: OK'; setappdata(0, 'ct_status', st);
catch ct_err
    diary(getappdata(0, 'ct_log'));
    fprintf(2, '\n*** ERRO no refaz: %s\n', ct_err.message);
    st = getappdata(0, 'ct_status'); st{end + 1} = ['refaz_massive_zf_svd: ERRO - ' ct_err.message]; setappdata(0, 'ct_status', st);
end

%% 2) Fase 2
fprintf('\n#### ETAPA 2/4: Fase 2 (inicio %s) ####\n', datestr(now));
EBN0 = -10:2:50; NSlot_MIMO = 3e5; NSlot_massive = 2000;
try
    Fase2
    st = getappdata(0, 'ct_status'); st{end + 1} = 'Fase 2: OK'; setappdata(0, 'ct_status', st);
catch ct_err
    fprintf(2, '\n*** ERRO na Fase 2: %s\n', ct_err.message);
    st = getappdata(0, 'ct_status'); st{end + 1} = ['Fase 2: ERRO - ' ct_err.message]; setappdata(0, 'ct_status', st);
end

%% 3) Extras da Fase 2
fprintf('\n#### ETAPA 3/4: extra_fase2 (inicio %s) ####\n', datestr(now));
try
    extra_fase2(2);
    st = getappdata(0, 'ct_status'); st{end + 1} = 'extra_fase2: OK'; setappdata(0, 'ct_status', st);
catch ct_err
    fprintf(2, '\n*** ERRO no extra_fase2: %s\n', ct_err.message);
    st = getappdata(0, 'ct_status'); st{end + 1} = ['extra_fase2: ERRO - ' ct_err.message]; setappdata(0, 'ct_status', st);
end

%% 4) Extras da Fase 1
fprintf('\n#### ETAPA 4/4: extra_fase1 (inicio %s) ####\n', datestr(now));
try
    extra_fase1(2);
    st = getappdata(0, 'ct_status'); st{end + 1} = 'extra_fase1: OK'; setappdata(0, 'ct_status', st);
catch ct_err
    fprintf(2, '\n*** ERRO no extra_fase1: %s\n', ct_err.message);
    st = getappdata(0, 'ct_status'); st{end + 1} = ['extra_fase1: ERRO - ' ct_err.message]; setappdata(0, 'ct_status', st);
end

%% Resumo
st = getappdata(0, 'ct_status');
fprintf('\n==== RESUMO (fim %s, duracao %.1f h) ====\n', datestr(now), ...
    (now - getappdata(0, 'ct_t0')) * 24);
for ct_i = 1:numel(st)
    fprintf('  %s\n', st{ct_i});
end
fprintf('Enviar ao Vasco: a pasta software_sm inteira (figures/, *_results.mat, *.txt).\n');
diary off;
