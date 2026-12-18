# 1. CARGA DE PAQUETES
# ---------------------------------------------------------------------

# Comprobar que estamos en la raíz del proyecto 
stopifnot(file.exists("Datos_paso3/tximport_object.rds"))

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
if (!requireNamespace("DESeq2", quietly = TRUE)) {
  BiocManager::install("DESeq2")
}

library(DESeq2)
library(ggplot2)
library(pheatmap)
library(ggrepel)

# 2. CARGA DE DATOS
# ---------------------------------------------------------------------

# Objeto generado con Salmon + tximport (countsFromAbundance = "no")
txi <- readRDS("Datos_paso3/tximport_object.rds")

# Estructura del objeto y dimensiones de la matriz de recuentos
names(txi)
txi$countsFromAbundance
dim(txi$counts)
head(txi$counts)

# Metadatos de las muestras
metadata <- read.csv("Datos_paso3/Metadata.csv")
str(metadata)

# 3. PREPARACIÓN DE LOS METADATOS
# ---------------------------------------------------------------------

# Normopeso se define como nivel de referencia: los log2 fold change
# se expresarán como Obeso1 respecto a Normopeso
metadata$Condition <- factor(
  metadata$Condition,
  levels = c("Normopeso", "Obeso1")
)
rownames(metadata) <- metadata$Sample

metadata
table(metadata$Condition)

# Las muestras deben coincidir en nombre y orden con la matriz de recuentos
stopifnot(all(colnames(txi$counts) == rownames(metadata)))

# 4. COMPROBACIÓN DE LA CALIDAD DE LOS RECUENTOS
# ---------------------------------------------------------------------

anyNA(txi$counts)
any(txi$counts < 0)

# Distribución de los recuentos y número de valores distintos.
summary(as.vector(txi$counts))
length(unique(as.vector(txi$counts)))

# 5. CREACIÓN DEL OBJETO DESeqDataSet
# ---------------------------------------------------------------------

# Se usa DESeqDataSetFromTximport: redondea los recuentos estimados por Salmon
# y conserva las longitudes medias de los transcritos para la normalización.
# Diseño ~ Condition: la expresión depende únicamente del grupo.
dds <- DESeqDataSetFromTximport(
  txi     = txi,
  colData = metadata,
  design  = ~ Condition
)

dds
design(dds)
levels(dds$Condition)

# 6. FILTRADO Y NORMALIZACIÓN
# ---------------------------------------------------------------------

# 6.1 Genes con recuentos muy bajos (criterio: < 10 recuentos en total)
recuento_total_por_gen <- rowSums(counts(dds))
summary(recuento_total_por_gen)
sum(recuento_total_por_gen < 10)
# No se eliminan genes porque no hay que filtrar (hay solo 37 genes)

# 6.2 Normalización (mediana de cocientes, incorporando longitudes).
# Se calcula aquí para inspeccionarla; DESeq() la reutilizará.
dds <- estimateSizeFactors(dds)

# 6.3 Genes con recuentos idénticos en todas las muestras
round(normalizationFactors(dds)[1:5, ], 3)   # factores por gen y muestra
genes_constantes <- apply(counts(dds), 1, function(x) length(unique(x)) == 1)
sum(genes_constantes)
sum(!genes_constantes)
counts(dds)[!genes_constantes, ]

# 7. TRANSFORMACIÓN PARA LA EXPLORACIÓN DE LAS MUESTRAS
# ---------------------------------------------------------------------

# Transformación de varianza estabilizada, usada solo para exploración (PCA); el contraste se realiza con los recuentos
# originales. Se emplea varianceStabilizingTransformation() porque vst() requiere un mayor número de genes que los 37 del panel.
vsd <- varianceStabilizingTransformation(dds, blind = TRUE, fitType = "mean")

# 8. ANÁLISIS DE COMPONENTES PRINCIPALES (PCA)
# ---------------------------------------------------------------------

# PCA con todos los genes del panel (ntop = nº de genes), ya que son solo 37
datos_pca <- plotPCA(vsd, intgroup = "Condition", ntop = nrow(vsd),
                     returnData = TRUE)

# Porcentaje de variación explicada por cada componente
porcentaje_varianza <- round(100 * attr(datos_pca, "percentVar"), 1)

datos_pca
porcentaje_varianza

# 9. AJUSTE DEL MODELO CON DESeq2
# ---------------------------------------------------------------------

# Normalización, estimación de la dispersión y test de Wald para cada gen.
# Se usa fitType = "mean" porque el ajuste paramétrico de la tendencia de
# dispersión no converge con un panel de solo 37 genes (el ajuste local
# también falla): se estima una dispersión media común a todos los genes.
dds <- DESeq(dds, fitType = "mean")

# Coeficientes estimados por el modelo
resultsNames(dds)

# Resumen de las dispersiones estimadas
summary(dispersions(dds))

# 10. RESULTADOS DEL CONTRASTE: OBESO1 vs NORMOPESO
# ---------------------------------------------------------------------

# Contraste Obeso1 frente a Normopeso (referencia). alpha = 0.05 define
# el umbral de significación usado por DESeq2 en el filtrado automático
res <- results(dds, contrast = c("Condition", "Obeso1", "Normopeso"),
               alpha = 0.05)

summary(res)
head(res[order(res$padj), ])

# Tabla de resultados como data.frame, con el nombre del gen como columna
resultados <- as.data.frame(res)
resultados$gen <- rownames(res)
rownames(resultados) <- resultados$gen

# 11. CLASIFICACIÓN DE LOS GENES
# ---------------------------------------------------------------------

# Criterio: p-valor < 0.05 y |log2FC| > 1. Con 37 genes,no es necesario 
# corregir por comparaciones múltiples; padj se conserva en la tabla.
umbral_p   <- 0.05
umbral_lfc <- 1

significativo <- !is.na(resultados$pvalue) &
  resultados$pvalue < umbral_p &
  abs(resultados$log2FoldChange) > umbral_lfc

resultados$clasificacion <- "No significativo"
resultados$clasificacion[significativo & resultados$log2FoldChange > 0] <- "Sobreexpresado en Obeso1"
resultados$clasificacion[significativo & resultados$log2FoldChange < 0] <- "Infraexpresado en Obeso1"

table(resultados$clasificacion)

# 12. VISUALIZACIÓN DE LOS RESULTADOS
# ---------------------------------------------------------------------

colores_grupo <- c(Normopeso = "steelblue", Obeso1 = "firebrick")
colores_clase <- c("No significativo"         = "grey60",
                   "Sobreexpresado en Obeso1" = "firebrick",
                   "Infraexpresado en Obeso1" = "steelblue")

# 12.1 PCA de las muestras (datos transformados con VST)
grafico_pca <- ggplot(datos_pca, aes(x = PC1, y = PC2, colour = Condition)) +
  geom_point(size = 4) +
  geom_text_repel(aes(label = name), show.legend = FALSE) +
  scale_colour_manual(values = colores_grupo) +
  labs(title = "PCA de las muestras (VST)",
       x = paste0("PC1 (", porcentaje_varianza[1], " %)"),
       y = paste0("PC2 (", porcentaje_varianza[2], " %)"), colour = NULL) +
  theme_minimal(base_size = 14) + theme(legend.position = "bottom")
grafico_pca

# 12.2 MA plot: log2 fold change frente a expresión media.

datos_ma <- plotMA(res, alpha = umbral_p, returnData = TRUE)  # devuelve los datos sin dibujar
datos_ma$gen <- rownames(res)
datos_ma$clasificacion <- resultados[datos_ma$gen, "clasificacion"]

grafico_ma <- ggplot(datos_ma, aes(x = mean, y = lfc, colour = clasificacion)) +
  geom_point(size = 2.5) +
  geom_hline(yintercept = 0) +
  geom_text_repel(data = subset(datos_ma, clasificacion != "No significativo"),
                  aes(label = gen), show.legend = FALSE) +
  scale_x_log10() +
  scale_colour_manual(values = colores_clase) +
  labs(title = "MA plot: Obeso1 frente a Normopeso",
       x = "Media de recuentos normalizados (escala log)",
       y = "log2 fold change", colour = NULL) +
  theme_minimal(base_size = 14) + theme(legend.position = "bottom")

grafico_ma

# 12.3 Volcano plot: log2 fold change frente a significación estadística

grafico_volcano <- ggplot(resultados, aes(x = log2FoldChange, y = -log10(pvalue),
                                          colour = clasificacion)) +
  geom_point(size = 2.5) +
  geom_hline(yintercept = -log10(umbral_p), linetype = "dashed") +
  geom_vline(xintercept = c(-umbral_lfc, umbral_lfc), linetype = "dashed") +
  geom_text_repel(data = subset(resultados, clasificacion != "No significativo"),
                  aes(label = gen), show.legend = FALSE) +
  scale_colour_manual(values = colores_clase) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.1))) +
  labs(title = "Volcano plot: Obeso1 frente a Normopeso",
       x = "log2 fold change", y = "-log10(p-valor)", colour = NULL) +
  theme_minimal(base_size = 14) + theme(legend.position = "bottom")

grafico_volcano

# 12.4 Heatmap de los 9 genes con menor p-valor

genes_heatmap <- rownames(res)[order(res$pvalue)][1:9]

anotacion_muestras <- data.frame(Grupo = metadata$Condition,
                                 row.names = rownames(metadata))

grafico_heatmap <- pheatmap(assay(vsd)[genes_heatmap, ],
         scale = "row",
         annotation_col = anotacion_muestras,
         annotation_colors = list(Grupo = colores_grupo),
         color = colorRampPalette(c("steelblue", "white", "firebrick"))(50),
         main = "Expresión relativa de los 9 genes con menor p-valor")


# 13. EXPORTACIÓN DE RESULTADOS
# ---------------------------------------------------------------------

dir.create("Resultados", showWarnings = FALSE)

# Resultados del contraste para los 37 genes, ordenados por pvalue
resultados_ordenados <- resultados[order(resultados$pvalue),
                                   c("gen", "baseMean", "log2FoldChange",
                                     "lfcSE", "stat", "pvalue", "padj",
                                     "clasificacion")]
write.csv(resultados_ordenados,
          "Resultados/DESeq2_resultados_completos.csv", row.names = FALSE)

# Genes con pvalue < 0.05 y |log2FC| > 1
write.csv(subset(resultados_ordenados, clasificacion != "No significativo"),
          "Resultados/DESeq2_genes_significativos.csv", row.names = FALSE)

# Recuentos normalizados (con las longitudes de gen incluidas)
recuentos_normalizados <- data.frame(gen = rownames(dds),
                                     counts(dds, normalized = TRUE))
write.csv(recuentos_normalizados,
          "Resultados/DESeq2_recuentos_normalizados.csv", row.names = FALSE)

# Tabla de expresión por persona y gen (recuentos normalizados)
tabla_expresion <- data.frame(
  gen     = genes_heatmap,
  round(counts(dds, normalized = TRUE)[genes_heatmap, ], 1),
  log2FC  = round(res[genes_heatmap, "log2FoldChange"], 2),
  p_valor = signif(res[genes_heatmap, "pvalue"], 2)
)
write.csv(tabla_expresion, "Resultados/Tabla_expresion_por_persona.csv", row.names = FALSE)

# Versiones de R y paquetes, para la reproducibilidad
writeLines(capture.output(sessionInfo()), "Resultados/R_sessionInfo.txt")
# 14. EXPORTACIÓN DE FIGURAS
# ---------------------------------------------------------------------
dir.create("Resultados/Figuras", showWarnings = FALSE)

ggsave("Resultados/Figuras/PCA.png",          grafico_pca,     width = 7, height = 5, dpi = 300)
ggsave("Resultados/Figuras/MA_plot.png",      grafico_ma,      width = 7, height = 6, dpi = 300)
ggsave("Resultados/Figuras/Volcano_plot.png", grafico_volcano, width = 7, height = 6, dpi = 300)
ggsave("Resultados/Figuras/Heatmap.png", grafico_heatmap$gtable, width = 7, height = 5, dpi = 300, bg = "white")
