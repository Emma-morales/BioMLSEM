library(GEOquery)
library(ineq)
library(caret)
library(randomForest)
library(Boruta)
library(readr)
library(nnet)
library(pROC)
library(ggplot2)


#objetivo 1:

# 1. Leer archivo CSV
datos <- read.csv(
  "C:/Users/USUARIO/Documents/BioMLSEM/Datos_todos_genes.csv",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)

# 2. Limpieza de datos

print("Ejecutando limpieza...")

# Conservar únicamente columnas numéricas
datos <- datos[, sapply(datos, is.numeric), drop = FALSE]

# Eliminar columnas con valores infinitos
datos <- datos[, sapply(datos, function(x) all(is.finite(x))), drop = FALSE]

# Eliminar columnas con datos faltantes
datos <- datos[, colSums(is.na(datos)) == 0, drop = FALSE]

# Eliminar columnas con valores negativos
datos <- datos[, sapply(datos, function(x) all(x >= 0)), drop = FALSE]

# Eliminar columnas duplicadas
datos <- datos[, !duplicated(as.list(datos)), drop = FALSE]

# 3. Transformación logarítmica base 2
datos_log <- as.data.frame(log2(datos + 1)) #suaviza los valores

# 4. Verificar resultado
dim(datos_log)
head(datos_log[, 1:min(5, ncol(datos_log))])
head(rownames(datos_log))
head(colnames(datos_log))

# 5. Exportar dataset transformado
write.csv(
  datos_log,
  "Matriz_Expresion_Log2.csv",
  row.names = TRUE,
  quote = FALSE
)



#objetivo 2

#Obtener metadata clínica

gse <- getGEO(
  "GSE213621",
  GSEMatrix = TRUE,
  getGPL = FALSE,
  destdir = "C:/Users/USUARIO/Documents/BioMLSEM/"
)

pheno <- pData(gse[[1]])

metadata <- data.frame(
  muestra = gsub("human liver sample ", "", pheno$title),
  fibrosis = pheno$`fibrotic stage:ch1`,
  stringsAsFactors = FALSE
)

metadata$muestra <- paste0("Sample_", metadata$muestra)
metadata$fibrosis <- gsub("fibrotic stage: ", "", metadata$fibrosis)

#Organizar metadata según las muestras del dataset

metadata_ordenado <- metadata[
  match(rownames(datos_log), metadata$muestra),
]

stopifnot(
  !anyNA(metadata_ordenado$muestra),
  all(metadata_ordenado$muestra == rownames(datos_log))
)


#descriptores

# DIMENSIÓN 1: GTI

media <- rowMeans(datos_log)
mediana <- apply(datos_log, 1, median)
p75 <- apply(datos_log, 1, quantile, probs = 0.75)
p90 <- apply(datos_log, 1, quantile, probs = 0.90)

umbral_90 <- quantile(as.matrix(datos_log), probs = 0.90)

prop_ae <- apply(datos_log, 1, function(x) {
  mean(x > umbral_90)
})


# DIMENSIÓN 2: TV

varianza <- apply(datos_log, 1, var)

cv <- apply(datos_log, 1, function(x) {
  if (mean(x) == 0) return(NA_real_)
  sd(x) / mean(x)
})

mad_val <- apply(datos_log, 1, mad)
gini <- apply(datos_log, 1, Gini)


# DIMENSIÓN 3: TC

entropia <- apply(datos_log, 1, function(x) {
  
  if (sum(x) == 0) return(NA_real_)
  
  p <- x / sum(x)
  p <- p[p > 0]
  
  -sum(p * log2(p))
})

numero_efectivo_genes <- 2^entropia

simpson <- apply(datos_log, 1, function(x) {
  
  if (sum(x) == 0) return(NA_real_)
  
  p <- x / sum(x)
  p <- p[p > 0]
  
  1 - sum(p^2)
})


# DIMENSIÓN 4: TSO

centroide_global <- colMeans(datos_log)

cor_centroide <- apply(datos_log, 1, function(x) {
  cor(x, centroide_global)
})

dist_euclideana <- apply(datos_log, 1, function(x) {
  sqrt(sum((x - centroide_global)^2))
})


# 4. CONSTRUIR DATASET FINAL
dataset_final <- data.frame(
  muestra = rownames(datos_log),
  estadio = metadata_ordenado$fibrosis,
  
  # GTI
  media,
  mediana,
  p75,
  p90,
  prop_ae,
  
  # TV
  varianza,
  cv,
  mad = mad_val,
  gini,
  
  # TC
  entropia,
  numero_efectivo_genes,
  simpson,
  
  # TSO
  cor_centroide,
  dist_euclideana
)

# Convertir estadio en variable categórica

dataset_final$estadio <- factor(
  dataset_final$estadio,
  levels = c("Control", "F0F1", "F2", "F3F4")
)

# Verificar estructura

str(dataset_final)
table(dataset_final$estadio)

#preparacion de predictores

# Separar variable objetivo

y <- dataset_final$estadio

# Seleccionar únicamente variables numéricas

x <- dataset_final[, setdiff(
  names(dataset_final),
  c("muestra", "estadio")
), drop = FALSE]

# Eliminar variables con valores faltantes o infinitos

validas <- sapply(x, function(columna) {
  all(is.finite(columna))
})

x <- x[, validas, drop = FALSE]

# Eliminar variables constantes

constantes <- sapply(x, function(columna) {
  length(unique(columna)) <= 1
})

x <- x[, !constantes, drop = FALSE]

# Verificar matriz final

dim(x)
names(x)
table(y)

stopifnot(ncol(x) > 0)
stopifnot(!anyNA(y))



#RFE:
set.seed(123)

# Configuración de RFE

ctrlRFE <- rfeControl(
  functions = rfFuncs,
  method = "repeatedcv",
  number = 5,
  repeats = 3
)

# Cantidades de variables que se evaluarán

tamanos <- unique(
  pmin(c(2, 5, 10), ncol(x))
)

# Ejecutar selección

resultadosRFE <- rfe(
  x = x,
  y = y,
  sizes = tamanos,
  rfeControl = ctrlRFE
)

# Resultados

print(resultadosRFE)

# Variables seleccionadas

vars_RFE <- predictors(resultadosRFE)

print(vars_RFE)

# Gráfico del procedimiento

plot(resultadosRFE, type = c("g", "o"))


#Boruta:
set.seed(123)

# Construir dataset para Boruta

datos_boruta <- data.frame(
  estadio = y,
  x
)

borutaOUT <- Boruta(
  estadio ~ .,
  data = datos_boruta,
  doTrace = 1,
  maxRuns = 200
)

# Resolver variables tentativas

borutaFinal <- TentativeRoughFix(borutaOUT)

# Obtener variables confirmadas

vars_Boruta <- getSelectedAttributes(
  borutaFinal,
  withTentative = FALSE
)

print(vars_Boruta)

# Visualizar importancia

plot(borutaFinal, las = 2)



#comparación de resultados:


comparacion <- data.frame(
  Variable = names(x),
  
  Seleccion_RFE = names(x) %in% vars_RFE,
  
  Seleccion_Boruta = names(x) %in% vars_Boruta
)

# Identificar variables seleccionadas por ambos métodos

comparacion$Seleccion_Compartida <-
  comparacion$Seleccion_RFE &
  comparacion$Seleccion_Boruta

# Ordenar para visualizar primero las compartidas

comparacion <- comparacion[
  order(
    !comparacion$Seleccion_Compartida,
    !comparacion$Seleccion_RFE,
    !comparacion$Seleccion_Boruta
  ),
]

print(comparacion)

# Exportar resultados

write.csv(
  comparacion,
  "Comparacion_Seleccion_Variables.csv",
  row.names = FALSE
)


#objetivo 3:

#creacion de modelos de ML para ver sus metricas usando la n cantidad de variables seleccionada en cada caso: normal, RFE y Boruta

set.seed(1234)

indice <- createDataPartition(
  y,
  p = 0.8,
  list = FALSE
) 

x_train <- x[indice,,drop = FALSE]
x_test <-  x[-indice,,drop=FALSE]

y_train <- y[indice]
y_test <-  y[-indice]

table(y_train)
table(y_test)

# RFE

set.seed(123)

control_RFE <- rfeControl(
  functions = rfFuncs,
  method = "repeatedcv",
  number = 5,
  repeats = 3
)

tamanos <- unique(
  pmin(c(2, 5, 10), ncol(x_train))
)

resultado_RFE <- rfe(
  x = x_train,
  y = y_train,
  sizes = tamanos,
  rfeControl = control_RFE
)

vars_RFE <- predictors(resultado_RFE)


# BORUTA

set.seed(123)

datos_boruta_train <- data.frame(
  estadio = y_train,
  x_train
)

resultado_Boruta <- Boruta(
  estadio ~ .,
  data = datos_boruta_train,
  doTrace = 1,
  maxRuns = 200
)

boruta_final <- TentativeRoughFix(resultado_Boruta)

vars_Boruta <- getSelectedAttributes(
  boruta_final,
  withTentative = FALSE
)


# VERIFICAR RESULTADOS

print(vars_RFE)
print(vars_Boruta)

stopifnot(length(vars_RFE) > 0)
stopifnot(length(vars_Boruta) > 0)


# CONSTRUIR LOS TRES CONJUNTOS

conjuntos <- list(
  Completo = names(x_train),
  RFE = vars_RFE,
  Boruta = vars_Boruta
)



# VALIDACIÓN CRUZADA

control_ML <- trainControl(
  method = "repeatedcv",
  number = 5,
  repeats = 3,
  classProbs = TRUE,
  savePredictions = "final"
)


# FUNCIÓN PARA ENTRENAR LOS MODELOS

entrenar_modelos <- function(variables, nombre) {
  
  # Datos de entrenamiento del escenario
  train_x <- x_train[, variables, drop = FALSE]
  
  set.seed(1234)
  
  # RANDOM FOREST
  modelo_RF <- train(
    x = train_x,
    y = y_train,
    method = "rf",
    trControl = control_ML,
    tuneLength = 3
  )
  
  set.seed(1234)
  
  # REGRESIÓN LOGÍSTICA MULTINOMIAL
  modelo_Log <- train(
    x = train_x,
    y = y_train,
    method = "multinom",
    preProcess = c("center", "scale"),
    trControl = control_ML,
    tuneLength = 3,
    trace = FALSE
  )
  
  return(list(
    RF = modelo_RF,
    Logistica = modelo_Log
  ))
}


# ENTRENAR LOS MODELOS EN LOS TRES ESCENARIOS

modelos <- lapply(
  names(conjuntos),
  function(nombre) {
    entrenar_modelos(
      conjuntos[[nombre]],
      nombre
    )
  }
)

names(modelos) <- names(conjuntos)


evaluar_modelo <- function(modelo, variables, nombre) {
  
  # Predicciones
  datos_test <- x_test[, variables, drop = FALSE]
  
  predicciones <- predict(
    modelo,
    newdata = datos_test
  )
  
  probabilidades <- predict(
    modelo,
    newdata = datos_test,
    type = "prob"
  )
  
  # Matriz de confusión
  cm <- confusionMatrix(
    predicciones,
    y_test
  )
  
  # Métricas por clase
  metricas_clase <- cm$byClass
  
  f1_macro <- mean(
    metricas_clase[, "F1"],
    na.rm = TRUE
  )
  
  balanced_acc <- mean(
    metricas_clase[, "Balanced Accuracy"],
    na.rm = TRUE
  )
  
  # Curvas ROC One-vs-Rest
  curvas_ROC <- list()
  auc_clases <- numeric(length(levels(y_test)))
  
  names(auc_clases) <- levels(y_test)
  
  for (clase in levels(y_test)) {
    
    referencia_binaria <- factor(
      ifelse(y_test == clase, "Si", "No"),
      levels = c("No", "Si")
    )
    
    roc_actual <- pROC::roc(
      response = referencia_binaria,
      predictor = probabilidades[, clase],
      levels = c("No", "Si"),
      direction = "<",
      quiet = TRUE
    )
    
    curvas_ROC[[clase]] <- roc_actual
    
    auc_clases[clase] <- as.numeric(
      pROC::auc(roc_actual)
    )
  }
  
  auc_macro <- mean(auc_clases)
  
  resultados <- data.frame(
    Escenario = nombre,
    Accuracy = as.numeric(cm$overall["Accuracy"]),
    Balanced_Accuracy = balanced_acc,
    F1_Macro = f1_macro,
    Kappa = as.numeric(cm$overall["Kappa"]),
    AUC_Macro = auc_macro
  )
  
  return(list(
    metricas = resultados,
    ROC = curvas_ROC,
    AUC_clases = auc_clases,
    matriz_confusion = cm$table
  ))
}



# RESULTADOS RANDOM FOREST

resultados_RF <- list()

for (nombre in names(conjuntos)) {
  
  resultados_RF[[nombre]] <- evaluar_modelo(
    modelo = modelos[[nombre]]$RF,
    variables = conjuntos[[nombre]],
    nombre = nombre
  )
}


# RESULTADOS REGRESIÓN LOGÍSTICA

resultados_Log <- list()

for (nombre in names(conjuntos)) {
  
  resultados_Log[[nombre]] <- evaluar_modelo(
    modelo = modelos[[nombre]]$Logistica,
    variables = conjuntos[[nombre]],
    nombre = nombre
  )
}

# UNIFICAR MÉTRICAS

tabla_RF <- do.call(
  rbind,
  lapply(resultados_RF, function(x) x$metricas)
)

tabla_Log <- do.call(
  rbind,
  lapply(resultados_Log, function(x) x$metricas)
)

tabla_comparacion <- rbind(
  cbind(Modelo = "Random Forest", tabla_RF),
  cbind(Modelo = "Regresión logística", tabla_Log)
)

rownames(tabla_comparacion) <- NULL

print(tabla_comparacion)


# EXPORTAR RESULTADOS

write.csv(
  tabla_comparacion,
  "Evaluacion_Comparativa_Modelos.csv",
  row.names = FALSE
)



# FUNCIÓN PARA GRAFICAR LAS CURVAS ROC

graficar_ROC <- function(resultado, titulo) {
  
  curvas <- resultado$ROC
  
  colores <- c("blue", "red", "darkgreen", "purple")
  
  plot(
    curvas[[1]],
    col = colores[1],
    lwd = 2,
    main = titulo,
    legacy.axes = TRUE
  )
  
  for (i in 2:length(curvas)) {
    
    plot(
      curvas[[i]],
      add = TRUE,
      col = colores[i],
      lwd = 2
    )
  }
  
  legend(
    "bottomright",
    legend = paste0(
      names(curvas),
      " (AUC = ",
      round(resultado$AUC_clases, 3),
      ")"
    ),
    col = colores,
    lwd = 2,
    cex = 0.8
  )
}


# GRAFICAR LOS SEIS ESCENARIOS

par(mfrow = c(2, 3))

for (nombre in names(conjuntos)) {
  
  graficar_ROC(
    resultados_RF[[nombre]],
    paste("Random Forest:", nombre)
  )
  
  graficar_ROC(
    resultados_Log[[nombre]],
    paste("Regresión logística:", nombre)
  )
}

par(mfrow = c(1, 1))


for (nombre in names(conjuntos)) {
  
  write.csv(
    resultados_RF[[nombre]]$matriz_confusion,
    paste0("Matriz_RF_", nombre, ".csv")
  )
  
  write.csv(
    resultados_Log[[nombre]]$matriz_confusion,
    paste0("Matriz_Logistica_", nombre, ".csv")
  )
}




#objetivo 4:


# 1. DEFINIR LOS DESCRIPTORES DE CADA DIMENSION

GTI_pca <- dataset_final[, c(
  "media", "mediana", "p75", "p90", "prop_ae"
)]

TV_pca <- dataset_final[, c(
  "varianza", "cv", "mad", "gini"
)]

TC_pca <- dataset_final[, c(
  "entropia", "simpson"
)]

TSO_pca <- dataset_final[, c(
  "cor_centroide", "dist_euclideana"
)]


# 2. VERIFICAR LOS DATOS

stopifnot(
  all(is.finite(as.matrix(GTI_pca))),
  all(is.finite(as.matrix(TV_pca))),
  all(is.finite(as.matrix(TC_pca))),
  all(is.finite(as.matrix(TSO_pca)))
)

# Comprobar que no existan variables constantes

stopifnot(
  all(sapply(GTI_pca, sd) > 0),
  all(sapply(TV_pca, sd) > 0),
  all(sapply(TC_pca, sd) > 0),
  all(sapply(TSO_pca, sd) > 0)
)


# 3. EJECUTAR LOS PCA

pca_GTI <- prcomp(
  GTI_pca,
  center = TRUE,
  scale. = TRUE
)

pca_TV <- prcomp(
  TV_pca,
  center = TRUE,
  scale. = TRUE
)

pca_TC <- prcomp(
  TC_pca,
  center = TRUE,
  scale. = TRUE
)

pca_TSO <- prcomp(
  TSO_pca,
  center = TRUE,
  scale. = TRUE
)


# 4. VARIANZA EXPLICADA

summary(pca_GTI)
summary(pca_TV)
summary(pca_TC)
summary(pca_TSO)


# 5. CARGAS DE LOS COMPONENTES

pca_GTI$rotation
pca_TV$rotation
pca_TC$rotation
pca_TSO$rotation


# 6. CONSTRUIR TABLA DE PUNTUACIONES

# Extraer puntuaciones PC1

subindices <- data.frame(
  muestra = dataset_final$muestra,
  estadio = dataset_final$estadio,
  GTI_PC1 = pca_GTI$x[, 1],
  TV_PC1 = -pca_TV$x[, 1],
  TC_PC1 = pca_TC$x[, 1],
  TSO_PC1 = pca_TSO$x[, 1]
)

# 7. REVISAR RESULTADOS

head(subindices)

summary(subindices)

# Correlaciones entre las cuatro puntuaciones

cor(
  subindices[, c(
    "GTI_PC1",
    "TV_PC1",
    "TC_PC1",
    "TSO_PC1"
  )]
)


# 8. EXPORTAR RESULTADOS

write.csv(
  subindices,
  "Subindices_Transcriptomicos.csv",
  row.names = FALSE
)




#objetivo 5:



# 1. REFERENCIAS ESTADISTICAS ROBUSTAS

# Definir dimensiones
dimensiones <- c("GTI", "TV", "TC", "TSO")

# Crear tabla de referencias
referencias <- data.frame(
  dimension = dimensiones,
  mediana = NA_real_,
  MAD = NA_real_
)

# Calcular referencias
for (i in seq_along(dimensiones)) {
  
  nombre <- dimensiones[i]
  
  puntuacion <- subindices[[paste0(nombre, "_PC1")]]
  
  referencias$mediana[i] <- median(puntuacion)
  referencias$MAD[i] <- mad(puntuacion)
}

# Verificar resultados
print(referencias)

# Verificar que las referencias sean validas
stopifnot(
  all(is.finite(referencias$mediana)),
  all(is.finite(referencias$MAD)),
  all(referencias$MAD > 0)
)



# 2. DISTANCIAS Y PUNTUACIONES DE ESTABILIDAD

# Crear tabla de resultados
estabilidad <- data.frame(
  muestra = subindices$muestra,
  estadio = subindices$estadio
)

# Calcular distancias y puntuaciones
for (i in seq_along(dimensiones)) {
  
  nombre <- dimensiones[i]
  
  puntuacion <- subindices[[paste0(nombre, "_PC1")]]
  
  referencia <- referencias$mediana[i]
  dispersion <- referencias$MAD[i]
  
  # Distancia robusta
  D <- abs(puntuacion - referencia) / dispersion
  
  # Estabilidad relativa
  S <- 1 / (1 + D)
  
  # Guardar resultados
  estabilidad[[paste0("D_", nombre)]] <- D
  estabilidad[[paste0("S_", nombre)]] <- S
}

# Revisar resultados
head(estabilidad)
summary(estabilidad)



# 3. VERIFICAR RESULTADOS

# Comprobar valores finitos
stopifnot(
  all(is.finite(as.matrix(
    estabilidad[, paste0("D_", dimensiones)]
  ))),
  all(is.finite(as.matrix(
    estabilidad[, paste0("S_", dimensiones)]
  )))
)

# Comprobar rango de estabilidad
stopifnot(
  all(as.matrix(
    estabilidad[, paste0("S_", dimensiones)]
  ) > 0),
  all(as.matrix(
    estabilidad[, paste0("S_", dimensiones)]
  ) <= 1)
)

# Revisar rangos
sapply(
  estabilidad[, paste0("S_", dimensiones)],
  range
)


# 4. CORRELACIONES ENTRE PUNTUACIONES DE ESTABILIDAD

# Seleccionar puntuaciones
scores_estabilidad <- estabilidad[
  , paste0("S_", dimensiones)
]

# Pearson
cor_estabilidad <- cor(
  scores_estabilidad,
  method = "pearson"
)

# Spearman
cor_estabilidad_spearman <- cor(
  scores_estabilidad,
  method = "spearman"
)

# Visualizar resultados
round(cor_estabilidad, 3)

round(cor_estabilidad_spearman, 3)


# 5. EXPORTAR RESULTADOS

write.csv(
  referencias,
  "Referencias_Robustas.csv",
  row.names = FALSE
)

write.csv(
  estabilidad,
  "Puntuaciones_Estabilidad.csv",
  row.names = FALSE
)

write.csv(
  cor_estabilidad,
  "Correlaciones_Estabilidad_Pearson.csv"
)

write.csv(
  cor_estabilidad_spearman,
  "Correlaciones_Estabilidad_Spearman.csv"
)




#objetivo 6:


# 1. Seleccionar las puntuaciones de estabilidad

datos_nivel2 <- estabilidad[, c(
  "S_GTI",
  "S_TV",
  "S_TC",
  "S_TSO"
)]

# 2. Verificar los datos

stopifnot(
  all(is.finite(as.matrix(datos_nivel2))),
  all(sapply(datos_nivel2, sd) > 0)
)


pca_estabilidad <- prcomp(
  datos_nivel2,
  center = TRUE,
  scale. = TRUE
)


# Varianza explicada

summary(pca_estabilidad)

# Cargas de los componentes

round(pca_estabilidad$rotation, 3)

# Autovalores

pca_estabilidad$sdev^2




# 2. CONSTRUCCION DE INDICADORES COMPUESTOS

# 2.1. Indicador con ponderacion uniforme

I_uniforme <- rowMeans(datos_nivel2)

# 2.2. Calcular pesos mediante las cargas del PC1

cargas_PC1 <- abs(pca_estabilidad$rotation[, 1])

pesos_PCA <- cargas_PC1 / sum(cargas_PC1)

print(pesos_PCA)
sum(pesos_PCA)

# 2.3. Indicador ponderado mediante PCA

I_PCA <- (
  pesos_PCA["S_GTI"] * estabilidad$S_GTI +
    pesos_PCA["S_TV"]  * estabilidad$S_TV +
    pesos_PCA["S_TC"]  * estabilidad$S_TC +
    pesos_PCA["S_TSO"] * estabilidad$S_TSO
)

# 2.4. Incorporar los indicadores a la tabla

estabilidad$I_uniforme <- I_uniforme
estabilidad$I_PCA <- I_PCA

# 2.5. Verificar resultados

summary(estabilidad$I_uniforme)
summary(estabilidad$I_PCA)

range(estabilidad$I_uniforme)
range(estabilidad$I_PCA)

stopifnot(
  all(is.finite(estabilidad$I_uniforme)),
  all(is.finite(estabilidad$I_PCA)),
  all(estabilidad$I_uniforme >= 0 &
        estabilidad$I_uniforme <= 1),
  all(estabilidad$I_PCA >= 0 &
        estabilidad$I_PCA <= 1)
)


# 3. COMPARACION DE INDICADORES

# 3.1. Correlaciones

cor(
  estabilidad$I_uniforme,
  estabilidad$I_PCA,
  method = "pearson"
)

cor(
  estabilidad$I_uniforme,
  estabilidad$I_PCA,
  method = "spearman"
)

# 3.2. Diferencias entre indicadores

diferencia <- estabilidad$I_PCA -
  estabilidad$I_uniforme

summary(diferencia)

# 3.3. Error cuadratico medio

RMSE <- sqrt(mean(diferencia^2))

RMSE

# 3.4. Diferencia absoluta media

DAM <- mean(abs(diferencia))

DAM

# 3.5. Diferencia absoluta maxima

DMAX <- max(abs(diferencia))

DMAX

# 3.6. Comparacion de ordenamiento

ranking_uniforme <- rank(
  estabilidad$I_uniforme,
  ties.method = "average"
)

ranking_PCA <- rank(
  estabilidad$I_PCA,
  ties.method = "average"
)

cor(
  ranking_uniforme,
  ranking_PCA,
  method = "spearman"
)




# 4. ANALISIS DE SENSIBILIDAD DE PONDERACIONES

# 4.1. Definir escenarios

escenarios <- c(0.50, 0.60, 0.70, 0.75, 0.80)

# 4.2. Construir indicadores para cada escenario

sensibilidad <- data.frame(
  muestra = estabilidad$muestra,
  estadio = estabilidad$estadio
)

for (peso_bloque in escenarios) {
  
  peso_TSO <- 1 - peso_bloque
  
  indicador <- (
    peso_bloque *
      rowMeans(estabilidad[, c(
        "S_GTI", "S_TV", "S_TC"
      )]) +
      peso_TSO * estabilidad$S_TSO
  )
  
  nombre <- paste0(
    "I_", peso_bloque * 100, "_",
    peso_TSO * 100
  )
  
  sensibilidad[[nombre]] <- indicador
}

# 4.3. Resumen estadistico

resumen_sensibilidad <- data.frame(
  escenario = names(sensibilidad)[-(1:2)],
  media = NA_real_,
  mediana = NA_real_,
  minimo = NA_real_,
  maximo = NA_real_
)

for (i in seq_along(escenarios)) {
  
  nombre <- names(sensibilidad)[i + 2]
  valores <- sensibilidad[[nombre]]
  
  resumen_sensibilidad$media[i] <- mean(valores)
  resumen_sensibilidad$mediana[i] <- median(valores)
  resumen_sensibilidad$minimo[i] <- min(valores)
  resumen_sensibilidad$maximo[i] <- max(valores)
}

print(resumen_sensibilidad)

# 4.4. Correlaciones respecto al escenario 75/25

referencia <- sensibilidad$I_75_25

correlaciones <- sapply(
  names(sensibilidad)[-(1:2)],
  function(nombre) {
    cor(referencia, sensibilidad[[nombre]],
        method = "spearman")
  }
)

print(correlaciones)

# 4.5. Comparacion de diferencias respecto al 75/25

diferencias <- sapply(
  names(sensibilidad)[-(1:2)],
  function(nombre) {
    mean(abs(referencia - sensibilidad[[nombre]]))
  }
)

print(diferencias)

# 4.6. Verificar rangos

stopifnot(
  all(sapply(
    sensibilidad[, -(1:2)],
    function(x) all(is.finite(x) & x >= 0 & x <= 1)
  ))
)




# objetivo 7
# GENERACION Y EXPORTACION DE RESULTADOS


# 1. ESTRUCTURA DE CARPETAS

carpeta_salida <- "Resultados_BioMLSEM"

carpetas <- c(
  "00_Documentacion",
  "01_Datos_Procesados",
  "02_Seleccion_Variables",
  "03_Evaluacion_Modelos",
  "03_Evaluacion_Modelos/Matrices_Confusion",
  "03_Evaluacion_Modelos/Curvas_ROC",
  "03_Evaluacion_Modelos/Modelos_Entrenados",
  "04_PCA",
  "04_PCA/Cargas_PCA",
  "04_PCA/Varianza_Explicada",
  "04_PCA/Graficos_PCA",
  "05_Estabilidad",
  "06_Indicadores_Compuestos",
  "06_Indicadores_Compuestos/Graficos",
  "07_Objetos_R"
)

for (carpeta in carpetas) {
  
  dir.create(
    file.path(carpeta_salida, carpeta),
    recursive = TRUE,
    showWarnings = FALSE
  )
  
}

# Funcion auxiliar para construir rutas

ruta <- function(carpeta, archivo) {
  
  file.path(carpeta_salida, carpeta, archivo)
  
}


# 2. OBJETIVO 1: DATOS PROCESADOS

write.csv(
  datos,
  ruta("01_Datos_Procesados",
       "Matriz_Expresion_Limpia.csv"),
  row.names = TRUE,
  quote = FALSE
)

write.csv(
  datos_log,
  ruta("01_Datos_Procesados",
       "Matriz_Expresion_Log2.csv"),
  row.names = TRUE,
  quote = FALSE
)

write.csv(
  metadata_ordenado,
  ruta("01_Datos_Procesados",
       "Metadata_Muestras.csv"),
  row.names = FALSE
)

write.csv(
  dataset_final,
  ruta("01_Datos_Procesados",
       "Dataset_Descriptores.csv"),
  row.names = FALSE
)

write.csv(
  x,
  ruta("01_Datos_Procesados",
       "Matriz_Predictores.csv"),
  row.names = TRUE
)

write.csv(
  data.frame(
    muestra = dataset_final$muestra,
    estadio = dataset_final$estadio
  ),
  ruta("01_Datos_Procesados",
       "Identificacion_Muestras.csv"),
  row.names = FALSE
)


# 3. OBJETIVO 2: SELECCION DE VARIABLES

# Recuperar las selecciones del objetivo 2
# antes de que las variables fueran recalculadas
# en el objetivo 3.

vars_RFE_obj2 <- predictors(resultadosRFE)

vars_Boruta_obj2 <- getSelectedAttributes(
  borutaFinal,
  withTentative = FALSE
)

write.csv(
  comparacion,
  ruta("02_Seleccion_Variables",
       "Comparacion_Seleccion_Variables.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(variable = vars_RFE_obj2),
  ruta("02_Seleccion_Variables",
       "Variables_RFE.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(variable = vars_Boruta_obj2),
  ruta("02_Seleccion_Variables",
       "Variables_Boruta.csv"),
  row.names = FALSE
)

write.csv(
  attStats(borutaFinal),
  ruta("02_Seleccion_Variables",
       "Importancia_Boruta.csv"),
  row.names = TRUE
)

png(
  ruta("02_Seleccion_Variables",
       "Grafico_Boruta.png"),
  width = 1400,
  height = 1000,
  res = 150
)

plot(borutaFinal, las = 2)

dev.off()


# 4. OBJETIVO 3: EVALUACION DE MODELOS

write.csv(
  tabla_comparacion,
  ruta("03_Evaluacion_Modelos",
       "Metricas_Modelos.csv"),
  row.names = FALSE
)


# Exportar matrices de confusion

for (nombre in names(conjuntos)) {
  
  write.csv(
    resultados_RF[[nombre]]$matriz_confusion,
    ruta(
      "03_Evaluacion_Modelos/Matrices_Confusion",
      paste0("Matriz_RF_", nombre, ".csv")
    )
  )
  
  write.csv(
    resultados_Log[[nombre]]$matriz_confusion,
    ruta(
      "03_Evaluacion_Modelos/Matrices_Confusion",
      paste0("Matriz_Logistica_", nombre, ".csv")
    )
  )
  
}


# Exportar AUC por clase

crear_tabla_auc <- function(resultados, nombre_modelo) {
  
  do.call(
    rbind,
    lapply(names(resultados), function(nombre) {
      
      data.frame(
        Modelo = nombre_modelo,
        Escenario = nombre,
        Clase = names(resultados[[nombre]]$AUC_clases),
        AUC = as.numeric(
          resultados[[nombre]]$AUC_clases
        )
      )
      
    })
  )
  
}

auc_RF <- crear_tabla_auc(
  resultados_RF,
  "Random Forest"
)

auc_Log <- crear_tabla_auc(
  resultados_Log,
  "Regresion Logistica"
)

tabla_auc <- rbind(auc_RF, auc_Log)

write.csv(
  tabla_auc,
  ruta("03_Evaluacion_Modelos",
       "AUC_Por_Clase.csv"),
  row.names = FALSE
)


# Exportar curvas ROC

for (nombre in names(conjuntos)) {
  
  png(
    ruta(
      "03_Evaluacion_Modelos/Curvas_ROC",
      paste0("ROC_RF_", nombre, ".png")
    ),
    width = 1400,
    height = 1000,
    res = 150
  )
  
  graficar_ROC(
    resultados_RF[[nombre]],
    paste("Random Forest:", nombre)
  )
  
  dev.off()
  
  
  png(
    ruta(
      "03_Evaluacion_Modelos/Curvas_ROC",
      paste0("ROC_Logistica_", nombre, ".png")
    ),
    width = 1400,
    height = 1000,
    res = 150
  )
  
  graficar_ROC(
    resultados_Log[[nombre]],
    paste("Regresion logistica:", nombre)
  )
  
  dev.off()
  
}


# 5. OBJETIVO 4: PCA

# Exportar puntuaciones representativas

write.csv(
  subindices,
  ruta("04_PCA",
       "Puntuaciones_PCA.csv"),
  row.names = FALSE
)


# Correlaciones entre dimensiones

cor_subindices <- cor(
  subindices[, c(
    "GTI_PC1",
    "TV_PC1",
    "TC_PC1",
    "TSO_PC1"
  )],
  method = "pearson"
)

write.csv(
  cor_subindices,
  ruta("04_PCA",
       "Correlaciones_Subindices.csv")
)


# Funcion para exportar cargas y varianza explicada

exportar_pca <- function(pca, nombre) {
  
  # Cargas
  
  write.csv(
    as.data.frame(pca$rotation),
    ruta(
      "04_PCA/Cargas_PCA",
      paste0("Cargas_", nombre, ".csv")
    ),
    row.names = TRUE
  )
  
  # Varianza explicada
  
  varianza <- as.data.frame(
    t(summary(pca)$importance)
  )
  
  varianza$Componente <- rownames(varianza)
  
  varianza <- varianza[, c(
    "Componente",
    setdiff(names(varianza), "Componente")
  )]
  
  write.csv(
    varianza,
    ruta(
      "04_PCA/Varianza_Explicada",
      paste0("Varianza_", nombre, ".csv")
    ),
    row.names = FALSE
  )
  
  # Grafico de varianza
  
  png(
    ruta(
      "04_PCA/Graficos_PCA",
      paste0("Screeplot_", nombre, ".png")
    ),
    width = 1200,
    height = 900,
    res = 150
  )
  
  screeplot(
    pca,
    main = paste("PCA:", nombre)
  )
  
  dev.off()
  
}


exportar_pca(pca_GTI, "GTI")
exportar_pca(pca_TV, "TV")
exportar_pca(pca_TC, "TC")
exportar_pca(pca_TSO, "TSO")


# 6. OBJETIVO 5: ESTABILIDAD TRANSCRIPTOMICA

write.csv(
  referencias,
  ruta("05_Estabilidad",
       "Referencias_Robustas.csv"),
  row.names = FALSE
)

write.csv(
  estabilidad,
  ruta("05_Estabilidad",
       "Puntuaciones_Estabilidad.csv"),
  row.names = FALSE
)

write.csv(
  cor_estabilidad,
  ruta("05_Estabilidad",
       "Correlaciones_Pearson.csv")
)

write.csv(
  cor_estabilidad_spearman,
  ruta("05_Estabilidad",
       "Correlaciones_Spearman.csv")
)


# Resumen descriptivo de las puntuaciones

resumen_estabilidad <- summary(
  estabilidad[, c(
    "S_GTI", "S_TV", "S_TC", "S_TSO"
  )]
)

write.csv(
  resumen_estabilidad,
  ruta("05_Estabilidad",
       "Resumen_Estabilidad.csv"),
  row.names = TRUE
)


# Resumen de estabilidad por estadio

resumen_por_estadio <- aggregate(
  estabilidad[, c(
    "S_GTI", "S_TV", "S_TC", "S_TSO"
  )],
  by = list(estadio = estabilidad$estadio),
  FUN = mean
)

write.csv(
  resumen_por_estadio,
  ruta("05_Estabilidad",
       "Estabilidad_Promedio_Por_Estadio.csv"),
  row.names = FALSE
)


# 7. OBJETIVO 6: INDICADORES COMPUESTOS

# Tabla general de indicadores

write.csv(
  sensibilidad,
  ruta("06_Indicadores_Compuestos",
       "Indicadores_Por_Escenario.csv"),
  row.names = FALSE
)


# Pesos derivados del PCA

tabla_pesos <- data.frame(
  Dimension = names(pesos_PCA),
  Peso = as.numeric(pesos_PCA)
)

write.csv(
  tabla_pesos,
  ruta("06_Indicadores_Compuestos",
       "Pesos_PCA.csv"),
  row.names = FALSE
)


# Comparacion de indicadores

comparacion_indicadores <- data.frame(
  Medida = c(
    "Pearson",
    "Spearman",
    "RMSE",
    "Diferencia absoluta media",
    "Diferencia absoluta maxima"
  ),
  Resultado = c(
    cor(
      estabilidad$I_uniforme,
      estabilidad$I_PCA,
      method = "pearson"
    ),
    cor(
      estabilidad$I_uniforme,
      estabilidad$I_PCA,
      method = "spearman"
    ),
    RMSE,
    DAM,
    DMAX
  )
)

write.csv(
  comparacion_indicadores,
  ruta("06_Indicadores_Compuestos",
       "Comparacion_Indicadores.csv"),
  row.names = FALSE
)


# Resumen de escenarios

write.csv(
  resumen_sensibilidad,
  ruta("06_Indicadores_Compuestos",
       "Resumen_Sensibilidad.csv"),
  row.names = FALSE
)


# Correlaciones de sensibilidad

write.csv(
  data.frame(
    Escenario = names(correlaciones),
    Correlacion_Spearman = as.numeric(correlaciones)
  ),
  ruta("06_Indicadores_Compuestos",
       "Correlaciones_Sensibilidad.csv"),
  row.names = FALSE
)


# Diferencias de sensibilidad

write.csv(
  data.frame(
    Escenario = names(diferencias),
    Diferencia_Absoluta_Media = as.numeric(diferencias)
  ),
  ruta("06_Indicadores_Compuestos",
       "Diferencias_Sensibilidad.csv"),
  row.names = FALSE
)


# Indicadores y estadio por muestra

write.csv(
  estabilidad[, c(
    "muestra",
    "estadio",
    "I_uniforme",
    "I_PCA"
  )],
  ruta("06_Indicadores_Compuestos",
       "Indicadores_Finales_Por_Muestra.csv"),
  row.names = FALSE
)


# Grafico comparativo de indicadores

png(
  ruta(
    "06_Indicadores_Compuestos/Graficos",
    "Comparacion_Indicadores.png"
  ),
  width = 1400,
  height = 1000,
  res = 150
)

plot(
  estabilidad$I_uniforme,
  estabilidad$I_PCA,
  xlab = "Indicador uniforme",
  ylab = "Indicador ponderado PCA",
  main = "Comparacion de indicadores",
  pch = 19
)

abline(0, 1, lty = 2, lwd = 2)

dev.off()


# Distribucion de los indicadores

png(
  ruta(
    "06_Indicadores_Compuestos/Graficos",
    "Distribucion_Indicadores.png"
  ),
  width = 1400,
  height = 1000,
  res = 150
)

boxplot(
  estabilidad$I_uniforme,
  estabilidad$I_PCA,
  names = c("Uniforme", "PCA"),
  ylab = "Puntuacion",
  main = "Distribucion de indicadores",
  col = "lightblue"
)

dev.off()


# 8. GUARDAR OBJETOS DE R

# Datos procesados

saveRDS(
  list(
    datos_limpios = datos,
    datos_log = datos_log,
    metadata = metadata_ordenado,
    dataset_final = dataset_final,
    predictores = x,
    variable_objetivo = y
  ),
  ruta("07_Objetos_R",
       "Datos_Procesados.rds")
)


# Modelos y seleccion de variables

saveRDS(
  list(
    RFE_objetivo2 = resultadosRFE,
    Boruta_objetivo2 = borutaFinal,
    RFE_entrenamiento = resultado_RFE,
    Boruta_entrenamiento = boruta_final,
    modelos = modelos,
    conjuntos_variables = conjuntos,
    resultados_RF = resultados_RF,
    resultados_Log = resultados_Log
  ),
  ruta("07_Objetos_R",
       "Modelos.rds")
)


# PCA

saveRDS(
  list(
    GTI = pca_GTI,
    TV = pca_TV,
    TC = pca_TC,
    TSO = pca_TSO,
    subindices = subindices,
    PCA_estabilidad = pca_estabilidad
  ),
  ruta("07_Objetos_R",
       "PCA.rds")
)


# Indicadores

saveRDS(
  list(
    referencias = referencias,
    estabilidad = estabilidad,
    pesos_PCA = pesos_PCA,
    indicador_uniforme = I_uniforme,
    indicador_PCA = I_PCA,
    sensibilidad = sensibilidad,
    resumen_sensibilidad = resumen_sensibilidad
  ),
  ruta("07_Objetos_R",
       "Indicadores.rds")
)


# 9. DOCUMENTACION DE RESULTADOS

readme <- c(
  "BIO MLSEM - RESULTADOS DEL ANALISIS TRANSCRIPTOMICO",
  "",
  "Esta carpeta contiene los resultados generados por el modulo",
  "de analisis transcriptomico.",
  "",
  "ESTRUCTURA:",
  "",
  "00_Documentacion: informacion de ejecucion y documentacion.",
  "01_Datos_Procesados: matrices y descriptores transcriptomicos.",
  "02_Seleccion_Variables: resultados de RFE y Boruta.",
  "03_Evaluacion_Modelos: metricas, matrices y curvas ROC.",
  "04_PCA: cargas, varianza explicada y puntuaciones.",
  "05_Estabilidad: referencias robustas y puntuaciones.",
  "06_Indicadores_Compuestos: indicadores y sensibilidad.",
  "07_Objetos_R: objetos recuperables mediante readRDS().",
  "",
  "DIMENSIONES TRANSCRIPTOMICAS:",
  "",
  "GTI: intensidad transcriptomica.",
  "TV: variabilidad transcriptomica.",
  "TC: complejidad transcriptomica.",
  "TSO: organizacion transcriptomica.",
  "",
  "INTERPRETACION:",
  "",
  "Las puntuaciones de estabilidad representan el alejamiento",
  "relativo respecto a referencias estadisticas de la cohorte.",
  "No representan estabilidad temporal ni diagnostico clinico.",
  "",
  "Los indicadores compuestos resumen las cuatro dimensiones.",
  "Sus valores deben interpretarse dentro del contexto del",
  "conjunto de datos y las referencias utilizadas.",
  "",
  "IMPORTANTE:",
  "",
  "La matriz logaritmica corresponde a la transformacion log2(x+1).",
  "Los resultados dependen de los datos y parametros utilizados.",
  "Consultar el informe tecnico para conocer las limitaciones",
  "metodologicas y la interpretacion de cada procedimiento."
)

writeLines(
  readme,
  ruta("00_Documentacion", "LEEME.txt")
)


# Guardar informacion de ejecucion

sink(
  ruta("00_Documentacion",
       "Informacion_Ejecucion.txt")
)

cat("INFORMACION DE EJECUCION\n")

cat("Fecha:", as.character(Sys.time()), "\n\n")

cat("Numero de muestras:",
    nrow(datos_log), "\n")

cat("Numero de genes:",
    ncol(datos_log), "\n\n")

cat("Distribucion de estadios:\n")
print(table(dataset_final$estadio))

cat("\nVersion de R:\n")
print(R.version.string)

cat("\nPaquetes y versiones:\n")
print(sessionInfo())

sink()


# 10. RESUMEN DE EXPORTACION

cat("EXPORTACION FINALIZADA\n")

cat(
  "\nCarpeta de resultados:\n",
  normalizePath(carpeta_salida),
  "\n"
)

cat(
  "\nMuestras procesadas:",
  nrow(datos_log),
  "\n"
)

cat(
  "Genes procesados:",
  ncol(datos_log),
  "\n"
)

cat(
  "Archivos y carpetas organizados por objetivo.\n"
)





