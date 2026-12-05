%% P6_procesamiento_PPG.m
% Práctica 6 - Caracterización de latencia digital y concordancia temporal
% en fotopletismografía (MAX30102 vs. Biopac SS4LA)
% Instrumentación Biomédica (NRC 16527)
%
% Pipeline completo para N sujetos x 2 registros:
%   A) SNR por PSD de Welch (ECG, PPG Biopac, PPG MAX30102)
%   B) Recorte por Trigger + interpolación spline a 1000 Hz
%   C) Filtro Butterworth 0.5-15 Hz de fase cero (filtfilt)
%   D) Latencia y jitter por xcorr de dPPG/dt en 12 ventanas de 10 s
%   E) PAT Biopac / MAX crudo / MAX compensado y error residual
%
% Requiere: Signal Processing Toolbox.
% Archivos esperados en cfg.carpeta:
%   P1_<ALU>_SUJ0Y_REG1.csv / _REG2.csv   (micro: Tiempo_us,Trigger,PPG_IR_MAX30102,PPG_RED_MAX30102)
%   P1_<ALU>_SUJ0Y_REG1.txt / _REG2.txt   (Biopac exportado: columnas t,CH1,CH2,CH3)

clear; clc; close all;

%% 0. CONFIGURACIÓN (ajusta solo esta sección)
cfg.ALU          = 'JGLC';       % iniciales (como en el nombre de archivo)
cfg.sujetos      = 1:6;
cfg.carpeta      = '';           % carpeta que CONTIENE sujeto1/ ... sujeto6/ ('' = la carpeta de este script)
cfg.fs           = 1000;         % Hz (Biopac y rejilla de interpolación)
cfg.biopac_hdr   = 13;           % líneas de encabezado del .txt de Biopac (BSL4 en español)
cfg.col          = struct('ecg',2,'ppg',3,'trig',4); % columnas del .txt (col 1 = tiempo)
cfg.win_s        = 10;           % ventana de xcorr (s)
cfg.nwin         = 12;           % ventanas por registro
cfg.maxlag_s     = 0.5;          % búsqueda de retardo en +-0.5 s
cfg.snr_min      = 12;           % dB
% Compensación del PAT:
%   'registro'  -> tau medio del propio registro (lo que pide la práctica)
%   'simetrico' -> (tau_REG1 + tau_REG2)/2 por sujeto (separa latencia de
%                  la diferencia fisiológica índice-medio, ver notas al final)
cfg.modo_comp    = 'registro';
% Corrección de deriva de reloj: el micro (micros()) y el Biopac no comparten reloj.
% En tus datos la duración medida por el Trigger difiere ~100 ppm (~12 ms en 121 s),
% lo que hace derivar tau_k dentro del registro. Con true se reescala el tiempo del
% micro para que su duración coincida con la del Trigger en Biopac (flancos de
% subida y bajada).
cfg.corregir_reloj = true;

% Resolver carpeta de datos
if isempty(cfg.carpeta)
    cfg.carpeta = fileparts(mfilename('fullpath'));
    if isempty(cfg.carpeta), cfg.carpeta = pwd; end
end
fprintf('P6_procesamiento_PPG v4 | buscando datos (en subcarpetas también) en:\n  %s\n', cfg.carpeta);
cfg.salida = fullfile(cfg.carpeta, 'resultados_P6');
if ~exist(cfg.salida,'dir'), mkdir(cfg.salida); end
ns = numel(cfg.sujetos);

%% 1. CARGA, ALINEACIÓN, SNR, FILTRADO Y XCORR
R = cell(ns,2);
for s = 1:ns
    id = sprintf('P1_%s_SUJ%02d', cfg.ALU, cfg.sujetos(s));
    for reg = 1:2
        fprintf('Procesando %s REG%d ...\n', id, reg);
        R{s,reg} = procesar_registro(cfg, id, reg, cfg.sujetos(s));
    end
end

%% 2. TABLA DE SNR
snr_tab = table();
for s = 1:ns
    for reg = 1:2
        r = R{s,reg};
        fila = table(cfg.sujetos(s), reg, r.snr_ecg, r.snr_bio, r.snr_max, ...
            (r.snr_bio < cfg.snr_min) || (r.snr_max < cfg.snr_min), ...
            'VariableNames', {'Sujeto','Registro','SNR_ECG_dB','SNR_PPG_Biopac_dB','SNR_PPG_MAX_dB','REPETIR'});
        snr_tab = [snr_tab; fila]; %#ok<AGROW>
    end
end
disp('=== SNR por registro ==='); disp(snr_tab);
writetable(snr_tab, fullfile(cfg.salida,'tabla_SNR.csv'));

%% 3. TABLA DE LATENCIA Y JITTER (por sujeto y grupo)
tau_ms = nan(ns,2); jit_ms = nan(ns,2);
for s = 1:ns
    for reg = 1:2
        tau_ms(s,reg) = mean(R{s,reg}.tau_k)*1e3;
        jit_ms(s,reg) = std(R{s,reg}.tau_k)*1e3;
    end
end
lat_tab = table(cfg.sujetos(:), tau_ms(:,1), jit_ms(:,1), tau_ms(:,2), jit_ms(:,2), ...
    'VariableNames', {'Sujeto','tau_REG1_ms','jitter_REG1_ms','tau_REG2_ms','jitter_REG2_ms'});
disp('=== Latencia (media) y jitter (desv. est. entre ventanas) ==='); disp(lat_tab);
writetable(lat_tab, fullfile(cfg.salida,'tabla_latencia.csv'));

fprintf('\nGRUPO (N=%d)\n', ns);
for reg = 1:2
    tau_pool = cell2mat(cellfun(@(c) c.tau_k(:), R(:,reg), 'UniformOutput', false))*1e3;
    fprintf('REG%d: tau = %.2f +- %.2f ms (entre sujetos) | jitter medio intra-sujeto = %.2f ms | desv. est. total (todas las ventanas) = %.2f ms\n', ...
        reg, mean(tau_ms(:,reg)), std(tau_ms(:,reg)), mean(jit_ms(:,reg)), std(tau_pool));
end
tau_sim = mean(tau_ms,2);            % (tau1+tau2)/2 -> latencia pura
delta   = (tau_ms(:,1)-tau_ms(:,2))/2; % diferencia fisiológica de sitio
fprintf('Latencia simétrica (REG1+REG2)/2: %.2f +- %.2f ms | offset de sitio: %.2f +- %.2f ms\n', ...
    mean(tau_sim), std(tau_sim), mean(delta), std(delta));

%% 4. PAT Y ERROR RESIDUAL
pat_rows = table();
pat_all = cell(ns,2);
for s = 1:ns
    for reg = 1:2
        switch cfg.modo_comp
            case 'registro',  tau_c = mean(R{s,reg}.tau_k);
            case 'simetrico', tau_c = mean([mean(R{s,1}.tau_k), mean(R{s,2}.tau_k)]);
            otherwise, error('cfg.modo_comp inválido');
        end
        P = calcular_pat(R{s,reg}, tau_c, cfg);
        pat_all{s,reg} = P;
        fila = table(cfg.sujetos(s), reg, P.nlat, P.nrech, tau_c*1e3, ...
            mean(P.pat_b)*1e3, std(P.pat_b)*1e3, ...
            mean(P.pat_mraw)*1e3, std(P.pat_mraw)*1e3, ...
            mean(P.pat_mcomp)*1e3, std(P.pat_mcomp)*1e3, ...
            mean(P.d_raw)*1e3, std(P.d_raw)*1e3, ...
            mean(P.d_comp)*1e3, std(P.d_comp)*1e3, ...
            'VariableNames', {'Sujeto','Registro','Latidos','Rechazados','tau_comp_ms', ...
            'PAT_Biopac_media','PAT_Biopac_sd','PAT_MAXcrudo_media','PAT_MAXcrudo_sd', ...
            'PAT_MAXcomp_media','PAT_MAXcomp_sd','dPAT_crudo_media','dPAT_crudo_sd', ...
            'dPAT_comp_media','dPAT_comp_sd'});
        pat_rows = [pat_rows; fila]; %#ok<AGROW>
    end
end
disp('=== PAT (ms) ==='); disp(pat_rows);
writetable(pat_rows, fullfile(cfg.salida,'tabla_PAT.csv'));

for reg = 1:2
    dr = cell2mat(cellfun(@(c) c.d_raw(:),  pat_all(:,reg), 'UniformOutput', false))*1e3;
    dc = cell2mat(cellfun(@(c) c.d_comp(:), pat_all(:,reg), 'UniformOutput', false))*1e3;
    fprintf('REG%d grupo: dPAT crudo = %.2f +- %.2f ms | dPAT compensado = %.2f +- %.2f ms\n', ...
        reg, mean(dr), std(dr), mean(dc), std(dc));
end

%% 4b. RESUMEN POR REGISTRO Y COMPARACIÓN PAREADA REG1 vs REG2
campos = {'SNR_ECG_dB','SNR_PPG_Biopac_dB','SNR_PPG_MAX_dB','DC_pct','Corr_pico','Latencia_ms','Jitter_ms', ...
          'PAT_Biopac_ms','PAT_MAXcrudo_ms','PAT_MAXcomp_ms','dPAT_crudo_ms','dPAT_comp_ms'};
V = nan(ns, 2, numel(campos));
for s = 1:ns
    for reg = 1:2
        r = R{s,reg};  P = pat_all{s,reg};
        v = [r.snr_ecg, r.snr_bio, r.snr_max, r.dc_pct, r.corr_pk, ...
             mean(r.tau_k)*1e3, std(r.tau_k)*1e3, ...
             mean(P.pat_b)*1e3, mean(P.pat_mraw)*1e3, mean(P.pat_mcomp)*1e3, ...
             mean(P.d_raw)*1e3, mean(P.d_comp)*1e3];
        V(s,reg,:) = reshape(v, 1, 1, []);
    end
end
Tr = array2table([repelem(cfg.sujetos(:),2,1), repmat([1;2],ns,1), reshape(permute(V,[2 1 3]),[],numel(campos))], ...
    'VariableNames', [{'Sujeto','Registro'}, campos]);
disp('=== Resumen por registro ==='); disp(Tr);
writetable(Tr, fullfile(cfg.salida,'tabla_resumen_registros.csv'));

G = nan(numel(campos), 5);
for c = 1:numel(campos)
    x1 = V(:,1,c);  x2 = V(:,2,c);
    G(c,:) = [mean(x1) std(x1) mean(x2) std(x2) ptest_pareada(x1,x2)];
end
grp = array2table(G, 'VariableNames', {'REG1_media','REG1_sd','REG2_media','REG2_sd','p_t_pareada'});
grp.Parametro = campos(:);  grp = grp(:, [end 1:end-1]);
disp('=== Comparación grupal pareada (media y d.e. entre sujetos) ==='); disp(grp);
writetable(grp, fullfile(cfg.salida,'tabla_grupal_pareada.csv'));

%% 5. FIGURAS
% 5.1 Latencia por ventana
figure('Name','Latencia por ventana','Color','w');
for reg = 1:2
    subplot(1,2,reg); hold on; grid on;
    for s = 1:ns
        plot(1:cfg.nwin, R{s,reg}.tau_k*1e3, '-o', 'DisplayName', sprintf('SUJ%02d',cfg.sujetos(s)));
    end
    xlabel('Ventana (10 s)'); ylabel('\tau_k (ms)'); title(sprintf('Registro %d', reg));
    if reg==1, legend('Location','best'); end
end
saveas(gcf, fullfile(cfg.salida,'fig_latencia_ventanas.png'));

% 5.2 Bland-Altman global del PAT (crudo vs compensado), todos los latidos de los 12 registros
figure('Name','Bland-Altman PAT','Color','w');
for k = 1:2
    subplot(1,2,k); hold on; grid on;
    prom = []; dif = [];
    for s = 1:ns
        for reg = 1:2
            P = pat_all{s,reg};
            prom = [prom; (P.pat_b + P.pat_mraw)/2*1e3]; %#ok<AGROW>
            if k==1, dif = [dif; P.d_raw*1e3]; else, dif = [dif; P.d_comp*1e3]; end %#ok<AGROW>
        end
    end
    scatter(prom, dif, 6, 'filled');
    m = mean(dif); sd = std(dif);
    yline(m,'r-'); yline(m+1.96*sd,'r--'); yline(m-1.96*sd,'r--');
    xlabel('PAT promedio (ms)'); ylabel('\DeltaPAT (ms)');
    if k==1, title('Pre-compensación'); else, title('Post-compensación'); end
    fprintf('Bland-Altman %s (n=%d latidos): sesgo %.2f ms, LoA [%.2f, %.2f] ms\n', ...
        title_k(k), numel(dif), m, m-1.96*sd, m+1.96*sd);
end
saveas(gcf, fullfile(cfg.salida,'fig_blandaltman_PAT.png'));

% 5.3 Verificación visual de un registro (primer sujeto, REG1)
r = R{1,1}; tt = (0:numel(r.ppg_b_f)-1)'/cfg.fs;
figure('Name','Verificación visual','Color','w');
ax1 = subplot(2,1,1); plot(tt, zscore(r.ecg)); hold on;
Pv = pat_all{1,1}; plot(tt(Pv.locsR), zscore_at(r.ecg, Pv.locsR), 'rv'); ylabel('ECG (z)'); grid on;
ax2 = subplot(2,1,2); plot(tt, zscore(r.ppg_b_f)); hold on; plot(tt, zscore(r.ppg_m_f));
legend('Biopac SS4LA','MAX30102'); xlabel('t (s)'); ylabel('PPG filtrado (z)'); grid on;
linkaxes([ax1 ax2],'x'); xlim([10 20]);
saveas(gcf, fullfile(cfg.salida,'fig_verificacion.png'));

% 5.4 Parámetros grupales: (a) SNR, (b) PAT medio
figure('Name','Parametros grupales','Color','w');
xo = [-0.14 0.14];
subplot(1,2,1);
mu = [G(1:3,1) G(1:3,3)];  sd = [G(1:3,2) G(1:3,4)];
bar(mu); hold on; grid on;
for k = 1:2, errorbar((1:3)+xo(k), mu(:,k), sd(:,k), 'k.', 'LineStyle','none'); end
set(gca,'XTickLabel',{'ECG','Biopac','MAX'}); ylabel('SNR (dB)'); yline(cfg.snr_min,'k--');
legend({'REG1','REG2'},'Location','northwest'); title('(a) Calidad espectral');
subplot(1,2,2);
mu = [G(8:10,1) G(8:10,3)];  sd = [G(8:10,2) G(8:10,4)];
bar(mu); hold on; grid on;
for k = 1:2, errorbar((1:3)+xo(k), mu(:,k), sd(:,k), 'k.', 'LineStyle','none'); end
set(gca,'XTickLabel',{'Biopac','MAX crudo','MAX comp.'}); ylabel('PAT medio (ms)');
legend({'REG1','REG2'},'Location','southwest'); title('(b) Comparación del PAT');
saveas(gcf, fullfile(cfg.salida,'fig_grupal.png'));

fprintf('\nListo. Resultados en: %s\n', cfg.salida);

%% ======================= FUNCIONES LOCALES =======================

function r = procesar_registro(cfg, id, reg, num)
    fs   = cfg.fs;
    nombre = sprintf('%s_REG%d', id, reg);
    fcsv = encontrar(cfg.carpeta, nombre, '.csv');
    ftxt = encontrar(cfg.carpeta, nombre, '.txt');

    % --- Carga micro ---
    T     = readtable(fcsv);
    t_us  = double(T.Tiempo_us);
    trg_m = double(T.Trigger);
    ir    = double(T.PPG_IR_MAX30102);

    % --- Carga Biopac ---
    B = readmatrix(ftxt, 'FileType','text', 'Delimiter','\t', 'NumHeaderLines', cfg.biopac_hdr);
    ecg   = B(:, cfg.col.ecg);
    ppg_b = B(:, cfg.col.ppg);
    trg_b = B(:, cfg.col.trig);

    % --- Recorte Biopac por flancos del Trigger (CH3) ---
    up = trg_b > (max(trg_b)+min(trg_b))/2;
    i0 = find(up,1,'first');  i1 = find(up,1,'last');
    if isempty(i0), error('%s: no se detectó el Trigger en Biopac', id); end

    % --- Recorte micro por Trigger y vector de tiempo en s ---
    upm = trg_m > 0.5*max(trg_m);
    j0 = find(upm,1,'first'); j1 = find(upm,1,'last');
    t  = (t_us(j0:j1) - t_us(j0))*1e-6;
    x  = ir(j0:j1);
    r.dc_pct = mean(x)/2^18*100;              % nivel DC (% del rango del ADC de 18 bits)
    if cfg.corregir_reloj
        esc = ((i1-i0)/fs) / t(end);          % duración Biopac / duración micro
        t   = t*esc;
        fprintf('   deriva de reloj micro vs Biopac: %.0f ppm\n', (esc-1)*1e6);
    end
    [t, iu] = unique(t);  x = x(iu);          % tiempos estrictamente crecientes

    % --- Rejilla común de 1000 Hz y spline cúbico ---
    dur = min(t(end), (i1-i0)/fs);
    N   = floor(dur*fs);
    tg  = (0:N-1)'/fs;
    ppg_m = interp1(t, x, tg, 'spline');
    ecg   = ecg(i0:i0+N-1);
    ppg_b = ppg_b(i0:i0+N-1);
    if dur < 119, warning('%s REG%d: registro de %.1f s (<120 s)', id, reg, dur); end

    % --- A) SNR (señales alineadas, sin filtrar) ---
    r.snr_ecg = snr_welch(ecg,   fs, [0.5 35], [40 100]);
    r.snr_bio = snr_welch(ppg_b, fs, [0.5 12], [15 35]);
    r.snr_max = snr_welch(ppg_m, fs, [0.5 12], [15 35]);
    if r.snr_bio < cfg.snr_min || r.snr_max < cfg.snr_min
        warning('%s REG%d: SNR PPG < %d dB -> REPETIR adquisición', id, reg, cfg.snr_min);
    end

    % --- C) Butterworth 4º orden 0.5-15 Hz, fase cero ---
    [z,p,k] = butter(4, [0.5 15]/(fs/2), 'bandpass');
    [sos,g] = zp2sos(z,p,k);
    pb = filtfilt(sos, g, detrend(ppg_b));
    pm = filtfilt(sos, g, detrend(ppg_m));

    % --- D) Derivadas normalizadas ---
    dB = gradient(pb)*fs;  dB = dB/std(dB);
    dM = gradient(pm)*fs;  dM = dM/std(dM);

    % Polaridad: el MAX30102 (reflectancia) suele invertirse respecto a un PPG
    % de Biopac. Se verifica con la xcorr de todo el registro.
    ml = round(cfg.maxlag_s*fs);
    Rg = xcorr(dM, dB, ml, 'normalized');
    if abs(min(Rg)) > max(Rg)
        fprintf('   polaridad invertida en MAX30102 -> se invierte la señal\n');
        pm = -pm;  dM = -dM;
    end

    % --- D) Correlación cruzada en 12 ventanas de 10 s ---
    Nw = cfg.win_s*fs;
    tau = nan(cfg.nwin,1);  cpk = nan(cfg.nwin,1);
    for kk = 1:cfg.nwin
        idx = (kk-1)*Nw + (1:Nw);
        if idx(end) > N, tau = tau(1:kk-1); cpk = cpk(1:kk-1); break; end
        [Rxy, lags] = xcorr(dM(idx), dB(idx), ml, 'normalized');
        [pk, im] = max(Rxy);
        tau(kk) = lags(im)/fs;               % >0: MAX30102 retrasado
        cpk(kk) = pk;                        % correlación en el pico
    end
    r.tau_k = tau;
    r.corr_pk = mean(cpk);

    % --- Guardar para PAT ---
    r.ecg = ecg; r.ppg_b_f = pb; r.ppg_m_f = pm; r.locs_R = [];
end

function P = calcular_pat(r, tau_c, cfg)
    fs = cfg.fs;  N = numel(r.ecg);

    % --- Picos R ---
    [b,a] = butter(2, [5 20]/(fs/2), 'bandpass');
    e = filtfilt(b, a, detrend(r.ecg));
    if abs(min(e)) > abs(max(e)), e = -e; end           % polaridad QRS
    [~, locsR] = findpeaks(e, 'MinPeakHeight', 0.4*prctile(e,99.8), ...
                              'MinPeakDistance', round(0.4*fs));

    dB = gradient(r.ppg_b_f)*fs;
    dM = gradient(r.ppg_m_f)*fs;

    nb = numel(locsR);
    tR = nan(nb,1); tB = nan(nb,1); tM = nan(nb,1);
    for n = 1:nb
        a0 = locsR(n) + round(0.05*fs);
        a1 = locsR(n) + round(0.50*fs);
        if n < nb, a1 = min(a1, locsR(n+1)-1); end
        if a1 > N || a1 <= a0, continue; end
        [~, ib] = max(dB(a0:a1));
        [~, im] = max(dM(a0:a1));
        L = a1-a0+1;
        if ib==1 || ib==L || im==1 || im==L, continue; end   % máximo en el borde: inválido
        tR(n) = locsR(n)/fs;
        tB(n) = (a0+ib-1)/fs;
        tM(n) = (a0+im-1)/fs;
    end
    ok = ~isnan(tR) & ~isnan(tB) & ~isnan(tM);

    % Rechazo de latidos atípicos (pie de onda tomado en otro ciclo/artefacto):
    % |d - mediana| > 5*sigma_MAD (sigma_MAD = 1.4826*MAD) o PAT_Biopac fuera de 100-500 ms
    d0  = tM - tB;
    dd  = d0(ok);  med = median(dd);  sg = 1.4826*median(abs(dd - med));
    pb0 = tB - tR;
    ok2 = ok & abs(d0 - med) < 5*sg & pb0 > 0.1 & pb0 < 0.5;
    P.nrech = sum(ok) - sum(ok2);
    ok = ok2;
    P.locsR = locsR;

    P.nlat     = sum(ok);
    P.pat_b    = tB(ok) - tR(ok);
    P.pat_mraw = tM(ok) - tR(ok);
    P.pat_mcomp= P.pat_mraw - tau_c;
    P.d_raw    = P.pat_mraw  - P.pat_b;
    P.d_comp   = P.pat_mcomp - P.pat_b;
end

function t = title_k(k)
    if k==1, t = 'pre-compensación'; else, t = 'post-compensación'; end
end

function p = ptest_pareada(x, y)
    % Prueba t pareada de dos colas (sin Statistics Toolbox: p vía función beta incompleta)
    d = x(:) - y(:);  n = numel(d);  df = n - 1;
    t = mean(d) / (std(d)/sqrt(n));
    p = betainc(df/(df + t^2), df/2, 0.5);
end

function f = encontrar(raiz, nombre, ext)
    % Busca nombre+ext de forma recursiva bajo raiz (y bajo pwd si no aparece)
    d = dir(fullfile(raiz, '**', [nombre ext]));
    if isempty(d), d = dir(fullfile(pwd, '**', [nombre ext])); end
    if isempty(d)
        error('No encuentro %s%s ni en subcarpetas de:\n  %s\n  %s\nAjusta cfg.carpeta.', nombre, ext, raiz, pwd);
    end
    f = fullfile(d(1).folder, d(1).name);
end

function snr = snr_welch(x, fs, bs, bn)
    nw  = 4*fs;
    [Pxx, f] = pwelch(detrend(x), hanning(nw), nw/2, nw, fs);
    Ps = bandpower(Pxx, f, bs, 'psd');
    Pn = bandpower(Pxx, f, bn, 'psd');
    snr = 10*log10(Ps/Pn);
end

function y = zscore_at(x, idx)
    z = zscore(x);  y = z(idx);
end

%% NOTAS
% 0) Con tus datos reales: tau sale NEGATIVO (el MAX30102 se adelanta al Biopac).
%    Revisa en la discusión si es retardo del filtro analógico del SS4LA (0.5-35 Hz)
%    o la convención de timestamp/Trigger; no es un error de signo del script.
% 1) Latencia vs. diferencia fisiológica: en REG1 el MAX30102 está en el índice y
%    el SS4LA en el medio; en REG2 al revés. Si el pulso llega al índice con una
%    diferencia d respecto al medio: tau_REG1 = L + d y tau_REG2 = L - d, entonces
%    L = (tau_REG1+tau_REG2)/2 (latencia del sensor) y d = (tau_REG1-tau_REG2)/2.
%    Con cfg.modo_comp = 'simetrico' se compensa con L. Con 'registro' se aplica
%    lo literal de la práctica (tau medio de cada registro).
% 2) butter(4,[0.5 15]) genera un pasa-banda de 8º orden (4 por cada borde) y
%    filtfilt duplica la atenuación. Si tu profesor entiende "4º orden" como
%    orden total, cambia butter(4,...) por butter(2,...).
% 3) La ventana de búsqueda del pie de onda es [R+50 ms, R+500 ms]; revisa
%    fig_verificacion.png y ajusta si tu PAT sale fuera de rango.
