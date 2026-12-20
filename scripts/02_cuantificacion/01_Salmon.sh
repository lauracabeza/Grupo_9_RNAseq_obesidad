
#!/bin/bash

# Actividad grupal RNA-seq
# Comparacion: Obeso1 frente a Normopeso
# Sincronizacion, indexacion y cuantificacion

set -euo pipefail

REF="Datos_Profesor/TallerGrupal_Ficheros"
OUT="Datos_Paso2"

MUESTRAS=(AbrahamSimpson HomerSimpson BartSimpson LisaSimpson MaggieSimpson)

mkdir -p "$OUT/Fastqs_sincronizados"
mkdir -p "$OUT/Salmon_results"
mkdir -p "$OUT/Identificadores"

# 1. Diagnostico de desincronizacion

for muestra in "${MUESTRAS[@]}"
do
    seqkit seq -n -i "$REF/Fastqs/${muestra}_R1.fastq.gz" |
        sed 's/\/1$//' > "$OUT/Identificadores/${muestra}_R1_ids.txt"

    seqkit seq -n -i "$REF/Fastqs/${muestra}_R2.fastq.gz" |
        sed 's/\/2$//' > "$OUT/Identificadores/${muestra}_R2_ids.txt"

    echo "Muestra: $muestra"

    paste "$OUT/Identificadores/${muestra}_R1_ids.txt" \
          "$OUT/Identificadores/${muestra}_R2_ids.txt" |
        awk '{
            if ($1==$2) correctas++
            else incorrectas++
        }
        END {
            print "Total:", NR
            print "Coincidentes:", correctas+0
            print "No coincidentes:", incorrectas+0
            print "Porcentaje:", 100*correctas/NR
        }'

done | tee "$OUT/Diagnostico_sincronizacion.txt"

# 2. Sincronizacion de las lecturas

for muestra in "${MUESTRAS[@]}"
do
    seqkit pair \
        --id-regexp '^(\S+)/[12]$' \
        -1 "$REF/Fastqs/${muestra}_R1.fastq.gz" \
        -2 "$REF/Fastqs/${muestra}_R2.fastq.gz" \
        -O "$OUT/Fastqs_sincronizados" \
        --save-unpaired
done

# 3. Validacion de las parejas recuperadas

for muestra in "${MUESTRAS[@]}"
do
    seqkit seq -n -i "$OUT/Fastqs_sincronizados/${muestra}_R1.fastq.gz" |
        sed 's/\/1$//' > "$OUT/Identificadores/${muestra}_R1_sync_ids.txt"

    seqkit seq -n -i "$OUT/Fastqs_sincronizados/${muestra}_R2.fastq.gz" |
        sed 's/\/2$//' > "$OUT/Identificadores/${muestra}_R2_sync_ids.txt"

    diff "$OUT/Identificadores/${muestra}_R1_sync_ids.txt" \
         "$OUT/Identificadores/${muestra}_R2_sync_ids.txt"

    comm -12 \
        <(sort "$OUT/Identificadores/${muestra}_R1_ids.txt") \
        <(sort "$OUT/Identificadores/${muestra}_R2_ids.txt") |
        diff - <(sort "$OUT/Identificadores/${muestra}_R1_sync_ids.txt")

    echo "$muestra: Sincronizacion correcta"
done | tee "$OUT/Validacion_sincronizacion.txt"

seqkit stats "$OUT"/Fastqs_sincronizados/*_R[12].fastq.gz |
    tee "$OUT/Estadisticas_sincronizacion.txt"

# 4. Construccion del indice de Salmon

salmon index \
    -t "$REF/Referencia.fasta" \
    -i "$OUT/Salmon_index" \
    -k 31 \
    -p 4

# 5. Comprobacion de transcritos duplicados

awk '
NR==FNR {
    gen[$1]=$2
    next
}
FNR==1 {
    print "Transcrito_conservado\tTranscrito_eliminado\tGen1\tGen2\tResultado"
    next
}
{
    if (!($1 in gen) || !($2 in gen))
        resultado="NO_ENCONTRADO"
    else if (gen[$1]==gen[$2])
        resultado="MISMO_GEN"
    else
        resultado="DISTINTO_GEN"

    print $1 "\t" $2 "\t" gen[$1] "\t" gen[$2] "\t" resultado
}
' "$REF/Transcrito_a_Gen.tsv" \
"$OUT/Salmon_index/duplicate_clusters.tsv" |
    tee "$OUT/Comprobacion_duplicados.tsv"

# 6. Mapeo y cuantificacion de transcritos

for muestra in "${MUESTRAS[@]}"
do
    salmon quant \
        -i "$OUT/Salmon_index" \
        -l A \
        -1 "$OUT/Fastqs_sincronizados/${muestra}_R1.fastq.gz" \
        -2 "$OUT/Fastqs_sincronizados/${muestra}_R2.fastq.gz" \
        -p 4 \
        -o "$OUT/Salmon_results/${muestra}"
done

# 7. Resumen de los resultados del mapeo

for muestra in "${MUESTRAS[@]}"
do
    echo "Muestra: $muestra"

    grep -E '"(num_processed|num_mapped|percent_mapped|detected_library_type|num_valid_targets|em_converged|num_orphan|num_dovetail_fragments)"' \
        "$OUT/Salmon_results/${muestra}/aux_info/meta_info.json"

    echo "------------------------"

done | tee "$OUT/Resumen_mapeo.txt"

# 8. Versiones de las herramientas

seqkit version
salmon --version

