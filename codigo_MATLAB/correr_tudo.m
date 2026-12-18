%% CORRER_TUDO  Corrida longa completa (PC fixo, MATLAB desktop).
%
%   >> cd <pasta>/software_sm
%   >> correr_tudo
%
%   Corre, por esta ordem, e sem intervencao:
%     1) Fase 1 (CSI perfeita)      EBN0 = -10:2:50, 1e6 slots MIMO, 5000 Massive
%     2) Fase 2 (CSI imperfeita)    EBN0 = -10:2:50, 3e5 slots MIMO, 2000 Massive
%     3) extra_fase2(2)             analises extra da Fase 2, estatistica longa
%     4) extra_fase1(2)             analises extra da Fase 1, estatistica longa
%   Duracao estimada: 12-20 h (depende da maquina). Cada etapa esta protegida por
%   try/catch: se uma falhar, as seguintes correm na mesma. Tudo o que aparece na
%   Command Window fica gravado em correr_tudo_<data>.txt.
%
%   Antes de correr: desligar a suspensao/hibernacao do PC e nao fechar o MATLAB.
%   No fim, enviar: a pasta figures/, os ficheiros *_results.mat e o .txt do log.
%
%   Nota: e um script (e nao uma funcao) porque Fase1/Fase2 sao scripts que limpam
%   o workspace; o estado desta corrida e guardado com setappdata(0, ...).

diary off; clear all; close all; clc; %#ok<CLALL>
setappdata(0, 'ct_t0', now);
setappdata(0, 'ct_log', fullfile(pwd, ['correr_tudo_' datestr(now, 'yyyymmdd_HHMM') '.txt']));
setappdata(0, 'ct_status', {});
diary(getappdata(0, 'ct_log'));
fprintf('==== CORRER_TUDO iniciado em %s ====\n', datestr(now));

% Figuras sempre em tema claro (o tema escuro do MATLAB R2025+ dava eixos pretos)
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

%% 1) Fase 1
fprintf('\n#### ETAPA 1/4: Fase 1 (inicio %s) ####\n', datestr(now));
EBN0 = -10:2:50; NSlot_MIMO = 1e6; NSlot_massive = 5000;
try
    Fase1
    st = getappdata(0, 'ct_status'); st{end + 1} = 'Fase 1: OK'; setappdata(0, 'ct_status', st);
catch ct_err
    fprintf(2, '\n*** ERRO na Fase 1: %s\n', ct_err.message);
    st = getappdata(0, 'ct_status'); st{end + 1} = ['Fase 1: ERRO - ' ct_err.message]; setappdata(0, 'ct_status', st);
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

%% 4) Extras da Fase 1 (usa Fase1_results.mat para a figura E)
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
fprintf('Log: %s\n', getappdata(0, 'ct_log'));
fprintf('Enviar ao Vasco: pasta figures/, *_results.mat e este log.\n');
diary off;