# Crear directorio de figuras
dir.create(
    "figuras/cuantificacion",
    recursive = TRUE,
    showWarnings = FALSE
)
# Figura 1. Sincronizacion de lecturas paired-end

# Datos obtenidos experimentalmente
muestras <- c("Abraham", "Homer", "Bart", "Lisa", "Maggie")

originales <- c(1320, 1320, 1328, 1320, 1328)
coincidentes <- c(352, 352, 400, 400, 400)
recuperadas <- c(1256, 1256, 1264, 1256, 1264)

# Calculo de porcentajes
antes <- coincidentes / originales * 100
despues <- recuperadas / originales * 100

datos <- rbind(antes, despues)

# Guardar figura en alta resolucion
png(
    "figuras/cuantificacion/Figura1_Sincronizacion.png",
    width = 2400,
    height = 1500,
    res = 300
)

par(
    mar = c(4, 4.5, 3, 1),
    family = "sans"
)

# Grafico de barras agrupadas
barras <- barplot(
    datos,
    beside = TRUE,
    names.arg = muestras,
    col = c("#A6CEE3", "#287FA9"),
    border = NA,
    ylim = c(0, 120),
    ylab = "Porcentaje (%)",
    main = "Sincronización de lecturas paired-end",
    cex.names = 0.9,
    cex.main = 1.1,
    yaxt = "n"
)

# Eje vertical
axis(2, at = seq(0, 100, 20), las = 1)

# Etiquetas de porcentajes
text(
    x = barras,
    y = datos + 3,
    labels = paste0(
        formatC(datos, format = "f", digits = 1,
                decimal.mark = ","),
        "%"
    ),
    cex = 0.8
)

# Leyenda
legend(
    "top",
    legend = c(
        "Coincidencia inicial",
        "Retención tras sincronización"
    ),
    fill = c("#A6CEE3", "#287FA9"),
    border = NA,
    bty = "n",
    horiz = TRUE,
    cex = 0.85
)

dev.off()


# Figura 2. Mapeo y cuantificacion genica

mapeados <- c(1256, 1256, 1264, 1256, 1264)
procesados <- recuperadas

png(
    "figuras/cuantificacion/Figura2_Cuantificacion.png",
    width = 3000,
    height = 1400,
    res = 300
)

par(mfrow = c(1, 2), family = "sans")

# PANEL A: Fragmentos mapeados

par(mar = c(4, 4.5, 3, 1))

barras <- barplot(
    mapeados,
    names.arg = muestras,
    col = "#287FA9",
    border = NA,
    ylim = c(0, 1500),
    ylab = "Número de fragmentos",
    main = "A. Mapeo con Salmon",
    cex.names = 0.8
)

text(
    barras,
    mapeados + 45,
    labels = mapeados,
    cex = 0.85
)

text(
    barras,
    mapeados / 2,
    labels = paste0(
        round(mapeados / procesados * 100), "%"
    ),
    col = "white",
    font = 2,
    cex = 0.9
)

# PANEL B: Cuantificacion genica

par(mar = c(1, 1, 3, 1))

plot.new()
plot.window(xlim = c(0, 10), ylim = c(0, 10))

title("B. Cuantificación génica")

rect(2, 7.5, 8, 9.5,
     col = "#E5F2F8", border = "#287FA9")

text(5, 8.8, "706", cex = 1.8, font = 2)
text(5, 8.1, "Transcritos de referencia", cex = 0.9)

arrows(5, 7.5, 5, 6.5, length = 0.1)
text(5.3, 7, "Salmon", pos = 4, cex = 0.8)

rect(2, 4.5, 8, 6.5,
     col = "#A6CEE3", border = "#287FA9")

text(5, 5.8, "679", cex = 1.8, font = 2)
text(5, 5.1, "Transcritos indexados", cex = 0.9)

arrows(5, 4.5, 5, 3.5, length = 0.1)
text(5.3, 4, "tximport", pos = 4, cex = 0.8)

rect(2, 1.5, 8, 3.5,
     col = "#287FA9", border = "#287FA9")

text(5, 2.8, "37", cex = 1.8,
     font = 2, col = "white")

text(5, 2.1, "Genes cuantificados",
     cex = 0.9, col = "white")

text(5, 0.9, "Matrices: 37 genes × 5 muestras",
     font = 2, cex = 0.9)

text(5, 0.3, "Recuentos, TPM y longitudes efectivas",
     cex = 0.75)

dev.off()

