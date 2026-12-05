%% PRACTICA 6 - PAT GRUPAL (JGLC) | MATLAB R2025b
% Procesamiento EXPLORATORIO de 12 registros.
% Requiere Signal Processing Toolbox.
% No modifica ningun archivo de adquisicion original.
% Antes de publicar el PAT deben inspeccionarse los eventos marcados y
% revisarse sistematicamente los trazados ECG/PPG de todos los sujetos.
clear; clc; close all;
fs = 1000;
t = (0:1/fs:120-1/fs)';
N = numel(t);
maxlag = round(0.12*fs);
winMin = round(0.10*fs);
winMax = round(0.45*fs);

% Filtros estables de fase cero (la clase del filtro es Butterworth).
[z,p,k] = butter(4,[0.5 15]/(fs/2),'bandpass');
[sosPPG,gPPG] = zp2sos(z,p,k);
[z,p,k] = butter(4,[0.5 35]/(fs/2),'bandpass');
[sosECG,gECG] = zp2sos(z,p,k);
[z,p,k] = butter(3,[5 22]/(fs/2),'bandpass');
[sosQRS,gQRS] = zp2sos(z,p,k);

carpetaSalida = fullfile(pwd,'RESULTADOS_PAT_GRUPAL');
if ~exist(carpetaSalida,'dir'), mkdir(carpetaSalida); end

% Tablas acumuladas, un registro por fila y un latido por fila.
T_resumen = table();
T_latidos = table();
fprintf('\n=== PAT GRUPAL JGLC - ANALISIS AUTOMATICO EXPLORATORIO ===\n');

for s = 1:6
    for r = 1:2
        nombre = sprintf('P1_JGLC_SUJ%02d_REG%d',s,r);
        fprintf('\nProcesando %s...\n',nombre);
        archivoBIO = [nombre '.txt'];
        archivoMAX = [nombre '.csv'];
        assert(isfile(archivoBIO) && isfile(archivoMAX), ...
            'Faltan datos para %s',nombre);

        % Lectura. La primera fila no numerica del TXT se elimina.
        B = rmmissing(readmatrix(archivoBIO));
        assert(size(B,2)>=4,'TXT Biopac sin 4 columnas en %s',nombre);
        tb = B(:,1); ecg = B(:,2); ppgBio = B(:,3); trigBio = B(:,4);
        M = readtable(archivoMAX);
        tm = double(M.Tiempo_us)/1e6;
        ppgMax = double(M.PPG_IR_MAX30102);
        trigMax = double(M.Trigger);

        % Origen sincronizado al inicio de la parte alta del Trigger.
        umbral = (min(trigBio)+max(trigBio))/2;
        activoBIO = trigBio > umbral;
        flancos = diff([false;activoBIO;false]);
        subidas = find(flancos==1); bajadas = find(flancos==-1)-1;
        assert(~isempty(subidas),'No se hallo Trigger Biopac en %s',nombre);
        [~,j] = max(bajadas-subidas);
        t0 = tb(subidas(j));
        durBio = tb(bajadas(j))-t0;
        assert(durBio>=120,'Trigger Biopac menor a 120 s en %s',nombre);
        tb = tb-t0;

        activoMAX = trigMax==1;
        tm = tm(activoMAX); ppgMax = ppgMax(activoMAX);
        [tm,iu] = unique(tm,'stable');
        ppgMax = ppgMax(iu);
        assert(tm(1)<=0.002 && tm(end)>=119.999, ...
            'Tiempo MAX no abarca 120 s en %s',nombre);

        % Interpolacion de ambos sistemas a 1000 Hz.
        ecgS = interp1(tb,ecg,t,'linear');
        bioS = interp1(tb,ppgBio,t,'linear');
        maxS = interp1(tm,ppgMax,t,'spline');
        assert(all(isfinite(ecgS)) && all(isfinite(bioS)) && ...
            all(isfinite(maxS)),'Muestras no finitas en %s',nombre);

        ECG = filtfilt(sosECG,gECG,detrend(ecgS));
        QRS = filtfilt(sosQRS,gQRS,detrend(ecgS));
        BIO = filtfilt(sosPPG,gPPG,detrend(bioS));
        MAX = filtfilt(sosPPG,gPPG,detrend(maxS));

        % Corregir polaridad relativa SIN alterar los datos crudos.
        [rp,~] = xcorr(MAX,BIO,maxlag,'normalized');
        [rn,~] = xcorr(-MAX,BIO,maxlag,'normalized');
        if max(rn)>max(rp), MAX=-MAX; end
        dBIO = gradient(BIO,1/fs);
        dMAX = gradient(MAX,1/fs);
        dBIO = dBIO/std(dBIO);
        dMAX = dMAX/std(dMAX);

        % Retardo en 12 ventanas de 10 s. Es desfase APARENTE,
        % no necesariamente un retraso exclusivamente electronico.
        tau = zeros(12,1);
        corrV = zeros(12,1);
        for v=1:12
            a=(v-1)*10000+1; b=v*10000;
            [C,lags]=xcorr(dMAX(a:b),dBIO(a:b),maxlag,'normalized');
            [corrV(v),ix]=max(C);
            tau(v)=lags(ix)*1000/fs;
        end
        tauMedia = mean(tau);
        jitter = std(tau);

        % Detector de QRS por energia, con umbral robusto por bloques de 2 s.
        energia = movmean([0;diff(QRS)].^2,round(0.06*fs));
        nb = floor(N/(2*fs));
        bloqueMax = max(reshape(energia(1:nb*2*fs),2*fs,nb),[],1);
        umbralQRS = 0.30*median(bloqueMax);
        [~,lQRS] = findpeaks(energia, ...
            'MinPeakDistance',round(0.42*fs), ...
            'MinPeakHeight',umbralQRS);

        % Para cada registro, determinar si los complejos R predominantes
        % tienen polaridad positiva o negativa; revisar visualmente siempre.
        nQ = numel(lQRS);
        ampPos=zeros(nQ,1); ampNeg=zeros(nQ,1);
        for j=1:nQ
            a=max(1,lQRS(j)-45); b=min(N,lQRS(j)+45);
            ampPos(j)=max(ECG(a:b));
            ampNeg(j)=-min(ECG(a:b));
        end
        usarPositivo = median(ampPos)>=median(ampNeg);
        lR=zeros(nQ,1);
        for j=1:nQ
            a=max(1,lQRS(j)-45); b=min(N,lQRS(j)+45);
            if usarPositivo
                [~,idx]=max(ECG(a:b));
            else
                [~,idx]=min(ECG(a:b));
            end
            lR(j)=a+idx-1;
        end
        lR=unique(lR);
        lR=lR(lR+winMax<=N);
        nR=numel(lR);
        assert(nR>30,'Muy pocos picos R detectados en %s',nombre);

        % PAT con maxima pendiente post-R en cada PPG, sin forzar que
        % MAX coincida con el evento elegido en Biopac.
        iBio=zeros(nR,1); iMax=zeros(nR,1);
        flagBorde=false(nR,1);
        for j=1:nR
            rango=(lR(j)+winMin):(lR(j)+winMax);
            [~,ib]=max(dBIO(rango));
            [~,im]=max(dMAX(rango));
            iBio(j)=rango(ib); iMax(j)=rango(im);
            flagBorde(j) = (ib<=6 || im<=6 || ...
                            ib>=numel(rango)-5 || im>=numel(rango)-5);
        end
        tR=t(lR);
        patB=(t(iBio)-tR)*1000;
        patM=(t(iMax)-tR)*1000;
        patComp=patM-tauMedia;
        delta=patM-patB;
        deltaComp=patComp-patB;

        % Revisiones de calidad: NO son exclusiones automaticas.
        RR=[NaN; diff(tR)];
        flagRR=(RR<0.35 | RR>1.50);
        flagRR(1)=false;
        flagDesfase=abs(delta-median(delta))>30; % umbral exploratorio
        flagRevision=flagBorde | flagRR | flagDesfase;

        nFlag=sum(flagRevision);
        nUsables=sum(~flagRevision);
        fprintf('  R=%d | para revisar=%d | tau=%+.2f ms | jitter=%.2f ms\n', ...
            nR,nFlag,tauMedia,jitter);

        % Tabla latido a latido, conservando TODOS los eventos.
        Ti=table(repmat(string(nombre),nR,1),(1:nR)',tR,RR, ...
            t(iBio),t(iMax),patB,patM,patComp,delta,deltaComp, ...
            flagBorde,flagRR,flagDesfase,flagRevision, ...
            'VariableNames',{'Registro','Latido','Tiempo_R_s','RR_s', ...
            'Tiempo_Bio_s','Tiempo_MAX_s','PAT_Bio_ms', ...
            'PAT_MAX_crudo_ms','PAT_MAX_comp_ms','Error_crudo_ms', ...
            'Error_comp_ms','Flag_Borde','Flag_RR','Flag_Diferencia', ...
            'Revisar_Visualmente'});
        T_latidos=[T_latidos;Ti]; %#ok<AGROW>

        % Resumen exploratorio por registro. No afirmar validacion final.
        Tr=table(string(nombre),nR,nFlag,nUsables,tauMedia,jitter, ...
            mean(corrV),mean(patB),std(patB),mean(patM),std(patM), ...
            mean(patComp),std(patComp),mean(delta),std(delta), ...
            mean(deltaComp),std(deltaComp), ...
            'VariableNames',{'Registro','Latidos_candidatos', ...
            'Latidos_para_revision','Latidos_sin_banderas','Tau_ms', ...
            'Jitter_ms','Correlacion','PAT_Bio_media_ms','PAT_Bio_DE_ms', ...
            'PAT_MAX_crudo_media_ms','PAT_MAX_crudo_DE_ms', ...
            'PAT_MAX_comp_media_ms','PAT_MAX_comp_DE_ms', ...
            'Error_crudo_media_ms','Error_crudo_DE_ms', ...
            'Error_comp_media_ms','Error_comp_DE_ms'});
        T_resumen=[T_resumen;Tr]; %#ok<AGROW>

        % Figura de auditoria de los puntos ECG/PPG (10-20 segundos).
        fig=figure('Visible','off','Color','w','Position',[100 100 1150 850]);
        subplot(3,1,1);
        plot(t,ECG,'k'); hold on;
        plot(tR,ECG(lR),'ro','MarkerSize',4);
        xlim([28 30]); ylabel('ECG'); grid on;
        title([nombre ': eventos ECG y PPG'],'Interpreter','none');
        subplot(3,1,2);
        plot(t,dBIO,'b'); hold on;
        plot(t(iBio),dBIO(iBio),'ro','MarkerSize',4);
        xlim([10 20]); ylabel('dPPG Biopac'); grid on;
        subplot(3,1,3);
        plot(t,dMAX,'r'); hold on;
        plot(t(iMax),dMAX(iMax),'ko','MarkerSize',4);
        xlim([10 20]); xlabel('Tiempo desde Trigger (s)');
        ylabel('dPPG MAX'); grid on;
        exportgraphics(fig,fullfile(carpetaSalida,[nombre '_Eventos_10a20s.png']), ...
            'Resolution',180);
        close(fig);
    end
end

writetable(T_resumen,fullfile(carpetaSalida,'PAT_RESUMEN_12_REGISTROS.csv'));
writetable(T_latidos,fullfile(carpetaSalida,'PAT_LATIDO_A_LATIDO_QC.csv'));

% Bland-Altman descriptivo global, agrupado (latidos no independientes).
fig=figure('Visible','off','Color','w','Position',[100 100 1200 520]);
pre=T_latidos.Error_crudo_ms;
post=T_latidos.Error_comp_ms;
subplot(1,2,1);
scatter((T_latidos.PAT_Bio_ms+T_latidos.PAT_MAX_crudo_ms)/2,pre,7,'filled');
hold on; yline(mean(pre),'k-'); yline(mean(pre)+1.96*std(pre),'r--');
yline(mean(pre)-1.96*std(pre),'r--');
xlabel('PAT medio (ms)'); ylabel('MAX - Biopac (ms)');
title('PAT sin compensar (exploratorio)'); grid on;
subplot(1,2,2);
scatter((T_latidos.PAT_Bio_ms+T_latidos.PAT_MAX_comp_ms)/2,post,7,'filled');
hold on; yline(mean(post),'k-'); yline(mean(post)+1.96*std(post),'r--');
yline(mean(post)-1.96*std(post),'r--');
xlabel('PAT medio (ms)'); ylabel('MAX - Biopac (ms)');
title('PAT compensado (exploratorio)'); grid on;
exportgraphics(fig,fullfile(carpetaSalida,'BlandAltman_Exploratorio.png'), ...
    'Resolution',200);
close(fig);

fprintf('\n===== TABLA RESUMEN - RESULTADOS EXPLORATORIOS =====\n');
disp(T_resumen(:,{'Registro','Latidos_candidatos', ...
    'Latidos_para_revision','PAT_Bio_media_ms', ...
    'PAT_MAX_crudo_media_ms','PAT_MAX_comp_media_ms', ...
    'Error_comp_media_ms'}));
fprintf('\nLISTO. Archivos guardados en:\n%s\n',carpetaSalida);
fprintf('NOTA: Revisar visualmente eventos antes de afirmar concordancia validada.\n');
%% PASO 47 - MISMO INTERVALO EN LAS TRES GRAFICAS

ax = findall(gcf,'Type','axes');
set(ax,'XLim',[28 30]);
