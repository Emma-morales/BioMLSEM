# BioMLSEM

Flujo de trabajo modular en R que desarrollé para caracterizar perfiles de expresión génica (RNA-Seq) de forma global, en lugar de evaluar cada gen por separado. Toma una matriz de expresión en escala lineal y no negativa (probado con FPKM y RPKM, muestras en filas y genes en columnas) y la resume en **14 descriptores estadísticos** agrupados en cuatro dimensiones:

- GTI (Intensidad global): media, mediana, P75, P90 y proporción de alta expresión ('prop_ae').
- TV (Variabilidad): varianza, CV, MAD y coeficiente de Gini.
- TC (Complejidad): entropía, número efectivo de genes e índice de Simpson.
- TSO (Organización estructural): correlación con el centroide y distancia euclidiana.

Qué hace

1. Limpia la matriz (descarta datos no numéricos, infinitos, faltantes, negativos y duplicados), aplica 'log2(x + 1)' y cruza con los metadatos de NCBI GEO.
2. Calcula los 14 descriptores y selecciona variables con RFE y Boruta.
3. Evalúa modelos exploratorios (Random Forest y regresión logística multinomial) en partición 80/20 con los predictores completos, los de RFE y los de Boruta.
4. Ejecuta PCA por dimensión y calcula puntuaciones de estabilidad relativa con mediana y MAD ('S = 1 / (1 + D)').
5. Integra las dimensiones en indicadores compuestos (uniforme y ponderado por PCA) con análisis de sensibilidad.
6. Exporta tablas, gráficos, objetos '.rds' y el registro del entorno en 'Resultados_BioMLSEM/', usando semillas fijas y validaciones con 'stopifnot()'.

Requisitos

Desarrollado en R 4.5.3 (64 bits) con 'GEOquery', 'ineq', 'caret', 'randomForest', 'Boruta', 'readr', 'nnet', 'pROC' y 'ggplot2'. No requiere GPU.

## Pruebas y alcance

Lo evalué en dos cohortes públicas de fibrosis hepática de NCBI GEO: **GSE213621** (368 muestras, 19.787 genes) y **GSE135251** (216 muestras, 41.867 genes).

Es una herramienta exploratoria: no identifica biomarcadores ni genes individuales, no tiene validez diagnóstica y sus puntuaciones dependen de la mediana y el MAD de cada cohorte, así que no se deben comparar entre estudios sin recalibrar.

Autor

Emmanuel Morales Loaiza 
Tutora: Dra. Iliana María Ramírez Velásquez  
Facultad de Ingeniería — Instituto Tecnológico Metropolitano (ITM)
