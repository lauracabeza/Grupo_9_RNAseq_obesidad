# Análisis de expresión diferencial de genes relacionados con la obesidad mediante RNA-seq

Actividad grupal de **Secuenciación y Ómicas de Próxima Generación**, Máster Universitario en Bioinformática (UNIR). Grupo 9.

**Autores:** José Manuel Buzón Martínez, Laura Cabeza Flores, Jose Manuel Camero Casares, Andrea Lorenzo Fernández y Esther Sapiña Hernández.

> Los datos son **simulados** y tienen fines exclusivamente docentes. Los resultados no permiten extraer conclusiones clínicas.

## Objetivo

Identificar genes diferencialmente expresados entre el grupo **Obeso1** (n = 2) y el grupo **Normopeso** (n = 3, referencia) en un panel de 37 genes relacionados con la obesidad, y explorar las funciones y rutas asociadas.

| Muestra | Grupo |
|---|---|
| AbrahamSimpson | Obeso1 |
| HomerSimpson | Obeso1 |
| BartSimpson | Normopeso |
| LisaSimpson | Normopeso |
| MaggieSimpson | Normopeso |

## Flujo de trabajo

```mermaid
flowchart TD
    A[FASTQ paired-end] --> B[Control de calidad: FastQC y MultiQC]
    B --> C[Sincronización de lecturas: SeqKit]
    C --> D[Cuantificación por transcrito: Salmon]
    D --> E[Agrupación por gen: tximport]
    E --> F[Expresión diferencial: DESeq2]
    E --> G[Expresión diferencial: edgeR]
    F --> H[Enriquecimiento funcional: Enrichr]
    G --> H
```

## Estructura del repositorio

```
data/
  raw/          FASTQ, referencia (Referencia.fasta), Transcrito_a_Gen.tsv y Design.csv
  processed/    Metadata.csv y tximport_object.rds
scripts/
  01_control_calidad/      manifest.csv
  02_cuantificacion/       01_Salmon.sh, 02_Tximport.R, 03_Figuras.R
  03_DESeq2/               03_DESeq2.R
  04_edgeR/                EdgeR (script de R, sin extensión)
  05_analisis_funcional/   EnrichR - Bubble + Net (script de R, sin extensión)
results/        Salidas de cada paso, numeradas igual que los scripts
figuras/        cuantificacion/, DESeq2/ y edgeR/
```

El informe MultiQC (`results/01_control_calidad/MultiQC/`) incluye además las muestras del grupo Obeso2, que no forman parte de este análisis.

## Preprocesamiento y cuantificación

- Los FASTQ originales tenían las parejas R1/R2 desincronizadas. Se emparejaron con `seqkit pair`, recuperando 1256-1264 pares de lecturas por muestra.
- El índice de Salmon (k = 31) contiene 679 transcritos de los 706 de la referencia, al descartar los duplicados.
- En las cinco muestras se asignó el 100 % de los fragmentos.
- Los transcritos se agruparon en 37 genes con tximport (`countsFromAbundance = "no"`).

## Análisis de expresión diferencial

| | DESeq2 | edgeR |
|---|---|---|
| Normalización | Mediana de cocientes, con corrección por longitud | TMM, sin corrección por longitud |
| Filtrado | Ninguno | `filterByExpr` (se conservan los 37 genes) |
| Dispersión | `fitType = "mean"` | `estimateDisp` |
| Contraste | Test de Wald, diseño `~ Condition` | Test F de cuasi-verosimilitud |
| Significación en los resultados | p < 0,05 (sin ajustar) y \|log2FC\| > 1 | FDR < 0,05, sin umbral de log2FC |
| Genes significativos | 2 | 9 |

En DESeq2 se usa `fitType = "mean"` porque, con solo 37 genes, los ajustes paramétrico y local de la dispersión fallan.

## Resultados principales

| Gen | log2FC DESeq2 | p DESeq2 | log2FC edgeR | FDR edgeR | Significativo en |
|---|---|---|---|---|---|
| LEPR | +1,96 | 0,000093 | +1,58 | 0,00061 | Ambos |
| MC4R | −1,74 | 0,0032 | −1,72 | 0,035 | Ambos |
| SH2B1 | +0,86 | 0,054 | +0,80 | < 0,001 | edgeR |
| PCSK1 | +0,85 | 0,055 | +0,80 | < 0,001 | edgeR |
| POMC | +0,83 | 0,060 | +0,80 | < 0,001 | edgeR |
| CADM2 | −0,82 | 0,065 | −0,80 | < 0,001 | edgeR |
| LEP | −0,81 | 0,069 | −0,80 | < 0,001 | edgeR |
| BDNF | −0,79 | 0,076 | −0,80 | < 0,001 | edgeR |
| NTRK2 | −0,69 | 0,118 | −0,80 | < 0,001 | edgeR |

Un log2FC positivo indica mayor expresión en Obeso1.

- **LEPR y MC4R** son el resultado más consistente: cumplen el criterio de ambos métodos.
- Los **otros siete genes** solo son significativos en edgeR, con FDR < 0,05 y cambios pequeños (|log2FC| ≈ 0,80). Con el umbral |log2FC| > 1 no pasarían en ninguno de los dos métodos.
- Los valores de FDR extremadamente bajos de esos siete genes en edgeR se deben a que los datos simulados apenas varían dentro de cada grupo. No deben interpretarse como una evidencia muy fuerte.

El **análisis de enriquecimiento funcional** se hizo con los nueve genes de la tabla, mediante Enrichr (GO Biological Process 2026, GO Molecular Function 2026, KEGG 2026 y Reactome 2024), mostrando términos con FDR < 0,05.

## Cómo reproducir el análisis

Los scripts se escribieron con distintas carpetas de trabajo, así que antes de ejecutarlos hay que colocar los archivos de entrada como espera cada uno.

| Script | Qué necesita |
|---|---|
| `01_Salmon.sh` | FASTQ en `Datos_Profesor/TallerGrupal_Ficheros/Fastqs/`; `Referencia.fasta` y `Transcrito_a_Gen.tsv` en `Datos_Profesor/TallerGrupal_Ficheros/`. Escribe en `Datos_Paso2/` |
| `02_Tximport.R` | Se ejecuta desde la misma carpeta, después del anterior |
| `03_Figuras.R` | Nada: los valores están escritos en el propio script |
| `03_DESeq2.R` | Carpeta `Datos_paso3/` con `tximport_object.rds` y `Metadata.csv` (de `data/processed/`). Escribe en `Resultados/` |
| `EdgeR` | En la carpeta de trabajo: `Metadata.csv`, `Gene_counts.csv`, `Gene_length.csv`, `Gene_TPM.csv` (de `results/02_cuantificacion/Tximport_results/`) y `DESeq2_resultados_completos.csv` |
| `EnrichR - Bubble + Net` | Conexión a internet. Hay que cambiar la ruta de salida de la última línea |

## Versiones

| Herramienta | Versión |
|---|---|
| Salmon | 2.13.0 |
| R (tximport) | 4.5.3 |
| tximport | 1.38.2 |
| R (DESeq2 y edgeR) | 4.6.1 |
| DESeq2 | 1.52.0 |
| edgeR | 4.10.7 |

El detalle de los paquetes está en los archivos `sessionInfo` de `results/`.

## Limitaciones

- Muestra muy pequeña (2 frente a 3) y datos simulados.
- La edad está confundida con el grupo: los dos individuos obesos son hombres adultos y los tres con normopeso son menores.
- Panel dirigido de 37 genes: no es un análisis de transcriptoma completo.

## Licencia

GPL-3.0. Ver el archivo `LICENSE`.
