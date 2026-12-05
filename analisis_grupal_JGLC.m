%% PRACTICA 6 - ANALISIS GRUPAL
clear; clc; close all;

% Configuracion
num_sujetos = 6;
num_registros = 2;

% Verificar los archivos antes del procesamiento
fprintf('===== VERIFICACION DE ARCHIVOS =====\n');

for s = 1:num_sujetos
    for r = 1:num_registros

        nombre = sprintf('P1_JGLC_SUJ%02d_REG%d',s,r);

        archivo_csv = [nombre '.csv'];
        archivo_txt = [nombre '.txt'];
        archivo_acq = [nombre '.acq'];

        if isfile(archivo_csv) && ...
           isfile(archivo_txt) && ...
           isfile(archivo_acq)

            fprintf('[OK] %s - Archivos completos\n',nombre);

        else
            fprintf('[FALTA] %s\n',nombre);
        end
    end
end

disp('Verificacion terminada');
%% PASO 22 - VERIFICAR TRIGGER DE LOS 12 REGISTROS

fprintf('\n===== REVISION DE TRIGGER BIOPAC =====\n');

for s = 1:6
    for r = 1:2

        nombre = sprintf('P1_JGLC_SUJ%02d_REG%d.txt',s,r);

        datos = readmatrix(nombre);
        datos = rmmissing(datos);

        % Tiempo y canal 3 de Biopac
        tiempo = datos(:,1);
        trigger = datos(:,4);

        % Detectar estado alto
        umbral = (max(trigger)+min(trigger))/2;
        estado = trigger > umbral;

        % Detectar flancos
        cambios = diff([false;estado;false]);

        subidas = find(cambios == 1);
        bajadas = find(cambios == -1)-1;

        if isempty(subidas) || isempty(bajadas)
            fprintf('[REVISAR] SUJ%02d REG%d: sin flancos\n',s,r);
            continue
        end

        % Pulso de mayor duracion
        [~,k] = max(bajadas-subidas);

        duracion = tiempo(bajadas(k))-tiempo(subidas(k));

        if duracion >= 120 && duracion <= 122
            estado_txt = 'OK';
        else
            estado_txt = 'REVISAR';
        end

        fprintf('[%s] SUJ%02d REG%d: %.3f s\n', ...
            estado_txt,s,r,duracion);
    end
end
%% PASO 23 - SINCRONIZACION GRUPAL

fs = 1000;
t_sync = (0:1/fs:120-1/fs)';

fprintf('\n===== SINCRONIZACION GRUPAL =====\n');

for s = 1:6
    for r = 1:2

        nombre = sprintf('P1_JGLC_SUJ%02d_REG%d',s,r);

        % Leer Biopac
        bio = rmmissing(readmatrix([nombre '.txt']));

        tiempo = bio(:,1);
        ecg = bio(:,2);
        ppg_bio = bio(:,3);
        trig_bio = bio(:,4);

        % Detectar Trigger Biopac
        umbral = (max(trig_bio)+min(trig_bio))/2;
        estado = trig_bio > umbral;

        cambios = diff([false;estado;false]);
        subidas = find(cambios == 1);
        bajadas = find(cambios == -1)-1;

        [~,k] = max(bajadas-subidas);
        tiempo_inicio = tiempo(subidas(k));

        % Tiempo relativo al Trigger
        t_bio_rel = tiempo-tiempo_inicio;

        % Leer MAX30102
        maxdatos = readtable([nombre '.csv']);

        t_max = double(maxdatos.Tiempo_us)/1e6;
        ir_max = double(maxdatos.PPG_IR_MAX30102);
        trig_max = double(maxdatos.Trigger);

        idx_max = trig_max == 1;
        t_max = t_max(idx_max);
        ir_max = ir_max(idx_max);

        [t_max,idx] = unique(t_max,'stable');
        ir_max = ir_max(idx);

        % Interpolacion
        ecg_sync = interp1(t_bio_rel,ecg,t_sync,'linear');
        bio_sync = interp1(t_bio_rel,ppg_bio,t_sync,'linear');
        max_sync = interp1(t_max,ir_max,t_sync,'spline');

        % Verificar valores faltantes
        n_nan = sum(isnan(ecg_sync)) + ...
                sum(isnan(bio_sync)) + ...
                sum(isnan(max_sync));

        if n_nan == 0
            fprintf('[OK] SUJ%02d REG%d - 120000 muestras\n',s,r);
        else
            fprintf('[REVISAR] SUJ%02d REG%d - %d NaN\n',s,r,n_nan);
        end
    end
end
%% PASO 24 - SNR GRUPAL DE LOS 12 REGISTROS

fs = 1000;
t_sync = (0:1/fs:120-1/fs)';

% Preparar tabla de resultados
resultados = zeros(12,3);
nombres = strings(12,1);
fila = 0;

% Parametros Welch: 4 segundos, 50% de traslape
ventana = hann(4*fs);
traslape = 2*fs;
nfft = 4*fs;

for s = 1:6
    for r = 1:2

        fila = fila + 1;
        nombre = sprintf('P1_JGLC_SUJ%02d_REG%d',s,r);
        nombres(fila) = nombre;

        % Leer Biopac
        bio = rmmissing(readmatrix([nombre '.txt']));

        t_bio = bio(:,1);
        ecg = bio(:,2);
        ppg = bio(:,3);
        trigger = bio(:,4);

        % Detectar flanco de subida
        umbral = (max(trigger)+min(trigger))/2;
        estado = trigger > umbral;
        cambios = diff([false;estado;false]);

        subidas = find(cambios == 1);
        bajadas = find(cambios == -1)-1;

        [~,k] = max(bajadas-subidas);
        t_inicio = t_bio(subidas(k));

        t_rel = t_bio-t_inicio;

        % Leer MAX30102
        maxdatos = readtable([nombre '.csv']);

        t_max = double(maxdatos.Tiempo_us)/1e6;
        ir = double(maxdatos.PPG_IR_MAX30102);
        trig = double(maxdatos.Trigger);

        activo = trig == 1;
        t_max = t_max(activo);
        ir = ir(activo);

        [t_max,idx] = unique(t_max,'stable');
        ir = ir(idx);

        % Interpolar a 1000 Hz
        ecg_sync = interp1(t_rel,ecg,t_sync,'linear');
        bio_sync = interp1(t_rel,ppg,t_sync,'linear');
        max_sync = interp1(t_max,ir,t_sync,'spline');

        % Eliminar tendencias
        ecg_sync = detrend(ecg_sync);
        bio_sync = detrend(bio_sync);
        max_sync = detrend(max_sync);

        % Welch
        [P_ecg,f] = pwelch(ecg_sync,ventana,traslape,nfft,fs);
        [P_bio,~] = pwelch(bio_sync,ventana,traslape,nfft,fs);
        [P_max,~] = pwelch(max_sync,ventana,traslape,nfft,fs);

        % SNR ECG
        SNR_ecg = 10*log10( ...
            bandpower(P_ecg,f,[0.5 35],'psd') / ...
            bandpower(P_ecg,f,[40 100],'psd'));

        % SNR PPG Biopac
        SNR_bio = 10*log10( ...
            bandpower(P_bio,f,[0.5 12],'psd') / ...
            bandpower(P_bio,f,[15 35],'psd'));

        % SNR PPG MAX30102
        SNR_max = 10*log10( ...
            bandpower(P_max,f,[0.5 12],'psd') / ...
            bandpower(P_max,f,[15 35],'psd'));

        resultados(fila,:) = [SNR_ecg,SNR_bio,SNR_max];

        fprintf('[OK] SUJ%02d REG%d | ECG %.2f | BIO %.2f | MAX %.2f dB\n', ...
            s,r,SNR_ecg,SNR_bio,SNR_max);
    end
end

% Crear tabla
T_SNR = table(nombres,resultados(:,1),resultados(:,2),resultados(:,3), ...
    'VariableNames',{'Registro','SNR_ECG_dB', ...
    'SNR_Biopac_dB','SNR_MAX30102_dB'});

disp(T_SNR);

% Guardar resultados
writetable(T_SNR,'SNR_12_Registros.csv');

disp('Tabla SNR guardada correctamente');