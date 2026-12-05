# Práctica 6 – Instrumentación Biomédica

## Caracterización Metrológica de Latencia Digital y Concordancia Temporal en Fotopletismografía: MAX30102 vs. Biopac SS4LA

### Datos del autor

- **Alumno:** Juan Giovani Landa Cervantes
- **Iniciales:** JGLC
- **Universidad:** Universidad Veracruzana
- **Carrera:** Instrumentación Electrónica
- **Experiencia educativa:** Instrumentación Biomédica

## Descripción del proyecto

El presente repositorio contiene los registros experimentales, códigos de procesamiento digital, resultados y documentación correspondientes a la Práctica 6 de Instrumentación Biomédica.

El estudio consiste en caracterizar la latencia digital y la dispersión temporal (jitter) del sensor fotopletismográfico MAX30102 respecto al transductor analógico Biopac SS4LA, mediante la adquisición simultánea de señales electrocardiográficas (ECG) y fotopletismográficas (PPG).

## Objetivo general

Determinar experimentalmente el retardo temporal determinista y su desviación estándar mediante correlación cruzada de la primera derivada de las señales PPG, evaluando la compensación metrológica del Tiempo de Llegada del Pulso (PAT).

## Configuración experimental

| Parámetro | Configuración |
|---|---|
| Microcontrolador | ESP32 |
| Sensor digital | MAX30102 |
| Sensor de referencia | Biopac SS4LA |
| Frecuencia de muestreo MAX30102 | 400 Hz |
| Frecuencia de muestreo Biopac | 1000 Hz |
| Periodo de muestreo MAX30102 | 2.5 ms |
| Resolución ADC | 18 bits |
| Ancho de pulso LED | 411 µs |
| Corriente LED IR | 8.4 mA |
| SAMPLE_AVG | 1 |
| Método de lectura | Interrupción física INT |
| Número de voluntarios | 6 |
| Número de registros | 12 |
| Duración nominal por registro | 120 segundos |
| Software de procesamiento | MATLAB |

## Sujetos de estudio

La adquisición experimental se realizó con seis voluntarios, tres hombres y tres mujeres.

| Sujeto | Iniciales | Sexo | Edad (años) | Estatura (cm) | Brazo derecho (cm) |
|---|---|---|---|---|---|
| SUJ01 | SMVE | M | 22 | 165 | 85 |
| SUJ02 | JGLC | M | 31 | 165 | 80 |
| SUJ03 | CCRM | F | 18 | 150 | 75 |
| SUJ04 | DCV | F | 21 | 152 | 75 |
| SUJ05 | CADA | M | 27 | 172 | 87 |
| SUJ06 | MIOA | F | 18 | 152 | 74 |

## Protocolo experimental

### REG1 – Configuración anatómica original

- MAX30102 colocado en el dedo índice derecho.
- Biopac SS4LA colocado en el dedo medio derecho.
- Adquisición simultánea de ECG, PPG y Trigger.

### REG2 – Intercambio de posición anatómica

- MAX30102 colocado en el dedo medio derecho.
- Biopac SS4LA colocado en el dedo índice derecho.
- Segunda adquisición sincronizada.

## Procesamiento digital de señales

El análisis de las señales se desarrolló mediante MATLAB, considerando las siguientes etapas:

1. Sincronización mediante los flancos del Trigger.
2. Interpolación cúbica spline a 1000 Hz.
3. Estimación de la densidad espectral de potencia mediante el método de Welch.
4. Cálculo de la relación señal a ruido (SNR).
5. Filtrado Butterworth pasa-banda de 0.5 a 15 Hz mediante filtfilt.
6. Obtención de la primera derivada temporal de las señales PPG.
7. Correlación cruzada normalizada en ventanas de 10 segundos.
8. Estimación de latencia determinista y jitter.
9. Detección de picos R del ECG.
10. Cálculo y compensación del PAT.
11. Análisis de concordancia mediante Bland–Altman.
12. Comparación estadística entre REG1 y REG2.

## Contenido del repositorio

- **Bitacora_Sujetos.csv:** datos antropométricos y parámetros experimentales de los seis voluntarios.
- **Archivos .csv:** señales crudas adquiridas mediante el MAX30102.
- **Archivos .acq:** registros originales del sistema Biopac.
- **Archivos .txt:** señales exportadas del sistema Biopac.
- **Archivos .ino:** firmware de adquisición para ESP32.
- **Archivos .m:** scripts de procesamiento y análisis en MATLAB.
- **Resultados:** tablas de SNR, latencia, jitter y PAT.
- **Gráficas:** representación de los resultados experimentales.
- **Reporte IEEE:** artículo técnico con metodología, resultados, discusión, conclusiones y referencias bibliográficas.

## Nomenclatura de los archivos

Los registros experimentales utilizan la nomenclatura establecida para la práctica:

`P1_JGLC_SUJ0Y_REGX`

Donde:

- **P1:** identificador del protocolo experimental.
- **JGLC:** iniciales del alumno.
- **SUJ0Y:** identificador del voluntario.
- **REGX:** número de registro experimental.

## Análisis de resultados

Los parámetros evaluados fueron:

- Relación señal a ruido del ECG.
- Relación señal a ruido del Biopac SS4LA.
- Relación señal a ruido del MAX30102.
- Correlación cruzada normalizada.
- Latencia determinista.
- Dispersión temporal (jitter).
- PAT de referencia.
- PAT sin compensación.
- PAT compensado.
- Error temporal residual.
- Concordancia mediante Bland–Altman.

Los resultados cuantitativos y las gráficas correspondientes se presentan en el reporte técnico con formato IEEE.

## Referencias bibliográficas

1. R. Pallàs-Areny, *Instrumentos electrónicos básicos*, Marcombo, 2006.
2. S. Franco, *Design with Operational Amplifiers and Analog Integrated Circuits*, McGraw-Hill, 1998.
3. J. G. Webster, *Medical Instrumentation: Application and Design*, Wiley, 2010.
4. M. Akay, *Wiley Encyclopedia of Biomedical Engineering*, Wiley, 2006.
5. R. S. Khandpur, *Handbook of Biomedical Instrumentation*, McGraw-Hill Education, 2014.
6. Maxim Integrated, *MAX30102 High-Sensitivity Pulse Oximeter and Heart-Rate Sensor for Wearable Health*, Datasheet.

## Autor

**Juan Giovani Landa Cervantes (JGLC)**

Universidad Veracruzana  
Instrumentación Electrónica  
Instrumentación Biomédica  
2026

---

