
# Actividad grupal RNA-seq
# Comparacion: Obeso1 frente a Normopeso
# Cuantificacion de la expresion a nivel genico

library(tximport)

# 1. Definir rutas

ref <- "Datos_Profesor/TallerGrupal_Ficheros"
out <- "Datos_Paso2/Tximport_results"

dir.create(out, recursive = TRUE, showWarnings = FALSE)

# 2. Cargar la correspondencia transcrito-gen

tx2gene <- read.delim(
    file.path(ref, "Transcrito_a_Gen.tsv"),
    header = FALSE,
    col.names = c("TXNAME", "GENEID")
)

# 3. Definir las muestras

muestras <- c(
    "AbrahamSimpson",
    "HomerSimpson",
    "BartSimpson",
    "LisaSimpson",
    "MaggieSimpson"
)

files <- file.path(
    "Datos_Paso2/Salmon_results",
    muestras,
    "quant.sf"
)

names(files) <- muestras

# 4. Comprobar los archivos de Salmon

stopifnot(all(file.exists(files)))

for (archivo in files) {
    quant <- read.delim(archivo)

    stopifnot(nrow(quant) == 679)
    stopifnot(all(quant$Name %in% tx2gene$TXNAME))
}

# 5. Importar y agrupar los transcritos por gen

txi <- tximport(
    files,
    type = "salmon",
    tx2gene = tx2gene,
    countsFromAbundance = "no",
    dropInfReps = TRUE
)

# 6. Validar las matrices obtenidas

stopifnot(all(dim(txi$counts) == c(37, 5)))
stopifnot(all(dim(txi$abundance) == c(37, 5)))
stopifnot(all(dim(txi$length) == c(37, 5)))

print(head(txi$counts))
print(head(txi$abundance))
print(head(txi$length))
print(colSums(txi$counts))

# 7. Crear los metadatos

metadata <- data.frame(
    Sample = muestras,
    Condition = c(
        "Obeso1",
        "Obeso1",
        "Normopeso",
        "Normopeso",
        "Normopeso"
    )
)

stopifnot(
    identical(metadata$Sample, colnames(txi$counts))
)

# 8. Exportar los resultados

write.csv(
    txi$counts,
    file.path(out, "Gene_counts.csv")
)

write.csv(
    txi$abundance,
    file.path(out, "Gene_TPM.csv")
)

write.csv(
    txi$length,
    file.path(out, "Gene_length.csv")
)

write.csv(
    metadata,
    file.path(out, "Metadata.csv"),
    row.names = FALSE
)

saveRDS(
    txi,
    file.path(out, "tximport_object.rds")
)

# 9. Registrar las versiones de R y paquetes

capture.output(
    sessionInfo(),
    file = file.path(out, "R_sessionInfo.txt")
)

print("Cuantificacion genica completada")

