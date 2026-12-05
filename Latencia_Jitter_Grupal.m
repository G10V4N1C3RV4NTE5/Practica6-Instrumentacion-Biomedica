%% PRACTICA 6 - LATENCIA Y JITTER GRUPAL
clear; clc; close all;

fs = 1000;
t_sync = (0:1/fs:120-1/fs)';

% Filtro Butterworth de cuarto orden
[z,p,k] = butter(4,[0.5 15]/(fs/2),'bandpass');
[sos,g] = zp2sos(z,p,k);

% Guardar resultados
resultados = zeros(12,4);
nombres = strings(12,1);
fila = 0;

for s = 1:6
    for r = 1:2

        fila = fila+1;
        nombre = sprintf('P1_JGLC_SUJ%02d_REG%d',s,r);
        nombres(fila) = nombre;

        % Leer Biopac
        bio = rmmissing(readmatrix([nombre '.txt']));

        tiempo = bio(:,1);
        ppg_bio = bio(:,3);
        trigger = bio(:,4);

        % Inicio del Trigger
        umbral = (max(trigger)+min(trigger))/2;
        estado = trigger > umbral;
        cambios = diff([false;estado;false]);

        subidas = find(cambios == 1);
        bajadas = find(cambios == -1)-1;

        [~,k] = max(bajadas-subidas);
        t_inicio = tiempo(subidas(k));
        t_bio = tiempo-t_inicio;

        % Leer MAX30102
        datos_max = readtable([nombre '.csv']);

        t_max = double(datos_max.Tiempo_us)/1e6;
        ir = double(datos_max.PPG_IR_MAX30102);
        trig = double(datos_max.Trigger);

        activo = trig==1;
        t_max = t_max(activo);
        ir = ir(activo);

        [t_max,idx] = unique(t_max,'stable');
        ir = ir(idx);

        % Interpolar
        bio_sync = interp1(t_bio,ppg_bio,t_sync,'linear');
        max_sync = interp1(t_max,ir,t_sync,'spline');

        % Filtrar
        bio_f = filtfilt(sos,g,detrend(bio_sync));
        max_f = filtfilt(sos,g,detrend(max_sync));

        % Comprobar polaridad con desfase bidireccional
        maxlag = round(0.12*fs);

        [rp,~] = xcorr(max_f,bio_f,maxlag,'normalized');
        [rn,~] = xcorr(-max_f,bio_f,maxlag,'normalized');

        if max(rn)>max(rp)
            max_f = -max_f;
        end

        % Primera derivada
        dBIO = gradient(bio_f,1/fs);
        dMAX = gradient(max_f,1/fs);

        dBIO = dBIO/std(dBIO);
        dMAX = dMAX/std(dMAX);

        % Doce ventanas de 10 segundos
        tau = zeros(12,1);
        corr_ventanas = zeros(12,1);

        for v = 1:12
            a = (v-1)*10000+1;
            b = v*10000;

            [R,lags] = xcorr( ...
                dMAX(a:b),dBIO(a:b), ...
                maxlag,'normalized');

            [corr_ventanas(v),pos] = max(R);
            tau(v) = lags(pos)*1000/fs;
        end

        % Media, jitter y correlacion
        latencia = mean(tau);
        jitter = std(tau);
        correlacion = mean(corr_ventanas);

        % Advertencia si una ventana llega al limite
        ventanas_limite = sum(abs(tau)>=0.95*maxlag*1000);

        resultados(fila,:) = ...
            [latencia,jitter,correlacion,ventanas_limite];

        fprintf(['SUJ%02d REG%d | Latencia %.2f ms | ' ...
                 'Jitter %.2f ms | Corr %.3f\n'], ...
                 s,r,latencia,jitter,correlacion);
    end
end

% Tabla final
T_Latencia = table( ...
    nombres,resultados(:,1),resultados(:,2), ...
    resultados(:,3),resultados(:,4), ...
    'VariableNames', ...
    {'Registro','Latencia_ms','Jitter_ms', ...
     'Correlacion','Ventanas_Limite'});

disp(T_Latencia);

writetable(T_Latencia,'Latencia_Jitter_12_Registros.csv');

disp('Analisis grupal de latencia y jitter terminado');
%% PASO 27 - COMPARACION REG1 VS REG2

% Separar los seis sujetos por configuracion
lat_REG1 = T_Latencia.Latencia_ms(1:2:12);
lat_REG2 = T_Latencia.Latencia_ms(2:2:12);

jitter_REG1 = T_Latencia.Jitter_ms(1:2:12);
jitter_REG2 = T_Latencia.Jitter_ms(2:2:12);

sujetos = (1:6)';

% Promedios grupales
fprintf('\n===== RESULTADOS GRUPALES =====\n');
fprintf('Latencia REG1: %.2f +/- %.2f ms\n', ...
    mean(lat_REG1),std(lat_REG1));

fprintf('Latencia REG2: %.2f +/- %.2f ms\n', ...
    mean(lat_REG2),std(lat_REG2));

fprintf('Jitter promedio REG1: %.2f ms\n',mean(jitter_REG1));
fprintf('Jitter promedio REG2: %.2f ms\n',mean(jitter_REG2));

% Graficas
figure('Name','Comparacion grupal REG1 vs REG2');

subplot(1,2,1)
plot(sujetos,lat_REG1,'bo-','LineWidth',1.5);
hold on;
plot(sujetos,lat_REG2,'rs-','LineWidth',1.5);
xlabel('Sujeto');
ylabel('Desfase aparente (ms)');
title('Comparacion de latencia');
legend('REG1','REG2','Location','best');
xticks(1:6);
grid on;

subplot(1,2,2)
bar(sujetos,[jitter_REG1 jitter_REG2]);
xlabel('Sujeto');
ylabel('Jitter (ms)');
title('Comparacion de jitter');
legend('REG1','REG2','Location','best');
xticks(1:6);
grid on;

% Guardar la figura y los resultados
exportgraphics(gcf,'Comparacion_Latencia_Jitter.png', ...
    'Resolution',300);

disp('Comparacion grupal guardada');