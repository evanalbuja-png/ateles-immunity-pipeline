Semana 4 completada - Dataset multi-especie descargado. Limitación: anotación de Ateles fusciceps no disponible en NCBI para GCA\_036589455.2. Se documentó ausencia de GFF3/proteoma asociado.



\## Semana 5 - Extracción de genes TLR (OE1)



\- Se extrajeron las secuencias CDS y proteínas de TLR1–TLR4 para todas las especies con anotación GFF3.

\- Se seleccionó automáticamente la isoforma con el CDS más largo por gen.

\- Se generaron 30 archivos CDS (.fna) y 30 archivos de proteínas (.faa).

\- Se identificaron dos genes no anotados:

&#x20; - Cebus\_imitator: TLR2

&#x20; - Sapajus\_apella: TLR1

\- Ateles\_fusciceps no pudo procesarse porque el ensamblaje disponible no posee anotación estructural en NCBI.

\- Se generó el reporte `results/logs/tlr\_extraction\_report.tsv`.

\- Se actualizó la cobertura de genes en `results/logs/tlr\_gene\_coverage.csv`.

## Semana 6 - Extracción y validación de factores de restricción retroviral

- Se implementó y ejecutó el extractor de factores de restricción:
  - TRIM5α
  - APOBEC3G
  - APOBEC3H
  - BST2

- Se generaron secuencias CDS y proteínas representativas utilizando la isoforma con CDS más largo por gen.

- Se incorporó una política de selección proteica:
  - `genomic_translation`: proteína derivada directamente de la traducción del CDS genómico.
  - `refseq`: proteína tomada desde anotación RefSeq cuando la traducción genómica presentó inconsistencias asociadas a anotaciones alternativas.

- Se resolvió el caso de APOBEC3G en *Callithrix jacchus*, donde la traducción genómica presentó múltiples codones STOP internos. La proteína representativa fue recuperada desde RefSeq y registrada mediante la columna `ProteinSource`.

- Se generó el reporte:
  - `results/logs/restriction_factor_extraction_report.tsv`

- Se generó la tabla de cobertura por especie:
  - `results/logs/restriction_factor_coverage.tsv`

- Los estados de cobertura fueron clasificados como:
  - `EXTRACTED`
  - `EXTRACTED_LOW_CONF`
  - `EXTRACTED_REFSEQ`
  - `GFF3_NOT_ANNOTATED`

- Se validó la presencia del dominio SPRY (PF00622) de TRIM5α mediante HMMER3 contra la base de datos Pfam-A.

- El dominio SPRY fue identificado en todas las proteínas TRIM5 evaluadas con coordenadas aproximadas entre los residuos 350–492, confirmando la presencia del dominio C-terminal característico.

- Los siguientes genes/especies con ausencia de anotación estructural GFF3 quedaron marcados para una futura validación mediante TBLASTN:
  - Ateles_fusciceps
  - APOBEC3G en algunas especies con ausencia de anotación `gene=` en GFF3

- Se documentó que la ausencia de anotación no representa ausencia biológica del gen, sino una limitación del ensamblaje/anotación disponible.

# Semana 7 - Integración de extracción de genes inmunes y matriz de cobertura

## Objetivo

Integrar los resultados de extracción de genes inmunes obtenidos durante las semanas anteriores en una matriz consolidada de cobertura por especie.

## Actividades realizadas

* Se corrigió el sistema de generación de cobertura de genes inmunes para evitar reportes inconsistentes entre módulos.

* Se revisó y normalizó la clasificación de estados de extracción para los genes TLR1-TLR4.

* Se estandarizaron los estados de cobertura utilizando categorías homogéneas:

  * EXTRACTED
  * EXTRACTED_LOW_CONF
  * EXTRACTED_REFSEQ
  * GFF3_NOT_ANNOTATED
  * NOT_FOUND

* Se verificó la integración de:

  * Genes TLR1-TLR4.
  * Factores de restricción antiviral:

    * TRIM5
    * APOBEC3G
    * APOBEC3H
    * BST2
    * MX1
    * MX2
    * OAS1
    * OAS2
  * Genes asociados al hospedador:

    * ACE2
    * CD4

* Se reemplazó el enfoque de cobertura separado para factores de restricción por una matriz integrada de cobertura génica (`gene_coverage.tsv`).

## Resultados

Se generó una matriz comparativa entre especies con el estado de recuperación de cada gen inmunológico.

Principales resultados:

* La mayoría de especies presentaron extracción exitosa de genes inmunes.
* Los casos donde un gen no estaba presente como anotación funcional fueron clasificados como `GFF3_NOT_ANNOTATED`.
* Ateles_fusciceps permanece como caso especial debido a la ausencia de una anotación GFF3 funcional disponible.

## Archivos generados/modificados

* `scripts/build_gene_coverage.py`
* `scripts/extract_target_genes.py`
* `scripts/extract_tlr_genes.py`
* `workflow/Snakefile`
* `results/logs/gene_coverage.tsv`
* `results/logs/tlr_extraction_report.tsv`
* `results/logs/target_gene_extraction_report.tsv`

## Estado

Pipeline de extracción y consolidación de genes inmunes completado. La matriz `gene_coverage.tsv` queda como salida principal para análisis comparativo entre especies.

# Semana 8 - OrthoFinder y curación de ortogrupos de genes inmunes

## Objetivo

Ejecutar OrthoFinder sobre los proteomas disponibles y establecer conjuntos de secuencias candidatos para los genes diana de inmunidad, incorporando Ateles fusciceps mediante identificación por homología cuando no existió anotación estructural GFF3 disponible.

La actividad corresponde a OE2, Tarea 2.1 de la Propuesta INABIO.

## Actividades realizadas

- Se prepararon los proteomas disponibles en un directorio de entrada limpio para OrthoFinder.
- Se ejecutó OrthoFinder v2 sobre los proteomas de las especies disponibles utilizando DIAMOND.
- Se generaron y revisaron los orthogroups correspondientes a los genes diana de inmunidad.
- Se construyeron consultas de referencia para los genes diana y se realizaron búsquedas de homología contra el proteoma completo de Ateles fusciceps.
- Se generó el proteoma completo de Ateles fusciceps a partir de su anotación disponible mediante la versión final del extractor.
- Se filtró la anotación GFF3 para trabajar con modelos génicos compatibles con la extracción proteica.
- Se identificaron los mejores hits de Ateles para los genes diana mediante DIAMOND.
- Se integraron los hits de Ateles con los orthogroups obtenidos mediante OrthoFinder.
- Se ensamblaron conjuntos de secuencias por gen diana para análisis posteriores.

## Curación de ortogrupos

Se identificaron varios casos en los que un orthogroup candidato contenía múltiples parálogos relacionados con el gen diana.

### TLR1

TLR1 presentó una ambigüedad con otros miembros de la familia TLR. La selección fue revisada mediante los nombres de producto de las proteínas RefSeq y se resolvió la asignación del candidato TLR1 frente a TLR10.

### TRIM5

El orthogroup OG0001356 presentó una composición incompatible con un conjunto limpio de ortólogos de TRIM5, incluyendo múltiples parálogos y cobertura de una sola especie.

OG0001356 fue excluido de los conjuntos finales.

Persisten tres candidatos single-copy para TRIM5:

- OG0007504
- OG0013262
- OG0014595

La selección definitiva entre estos candidatos queda abierta para Semana 9.

### APOBEC3G

El orthogroup inicialmente seleccionado como candidato principal para APOBEC3G fue OG0000063.

La inspección de los headers mostró que el orthogroup no era específico de APOBEC3G:

- APOBEC-3G: 31 secuencias
- APOBEC-3A: 9 secuencias
- APOBEC-3B: 3 secuencias
- Ateles fusciceps: 1 modelo identificado por homología

Por lo tanto, OG0000063 fue clasificado como un orthogroup mixto de parálogos APOBEC3 y no se utilizó directamente como conjunto de ortólogos de APOBEC3G.

Se generó un conjunto final específico de APOBEC3G:

`results/target_gene_sets/APOBEC3G__OG0000063.final.faa`

El FASTA final contiene 9 secuencias:

- 8 secuencias de referencia anotadas como APOBEC3G, una por especie disponible.
- 1 secuencia de Ateles fusciceps identificada por homología.

La secuencia de Ateles corresponde al modelo:

`maker-Ateles_fusciceps680-snap-gene-7.5`

El mejor hit de homología observado fue:

- identidad: 83.4%
- longitud alineada: 391 aa
- E-value: 4.29e-259
- bitscore: 705.0
- orthogroup de referencia: OG0000063

La secuencia de Ateles tiene 384 aa.

## Otros casos especiales

APOBEC3H, CD4 y OAS1 presentaron inicialmente discrepancias respecto a la expectativa de orthogroup. La revisión confirmó que la exclusión de archivos legacy no modificó los mejores hits seleccionados.

Los mejores hits permanecieron idénticos antes y después de dicha exclusión:

- APOBEC3H: XP_017400083.1
- CD4: XP_021526653.1
- OAS1: XP_021531184.1

La integración se realiza por `target_gene` y `ateles_gene_id`, no por asumir que el orthogroup del hit de homología debe coincidir necesariamente con el orthogroup que ancló la referencia.

Por tanto, estos casos no representan un fallo del ensamblaje de los conjuntos de genes.

## Resultados principales

Se generaron conjuntos candidatos de secuencias para:

- TLR1
- TLR2
- TLR3
- TLR4
- TRIM5
- APOBEC3G
- APOBEC3H
- BST2
- MX1
- MX2
- OAS1
- OAS2
- CD4
- ACE2

Además, se conservaron candidatos alternativos cuando la evidencia de ortología todavía no permitió seleccionar un único orthogroup.

Se excluyó:

- TRIM5 / OG0001356 por composición paralógica incompatible.

Se reclasificó:

- APOBEC3G / OG0000063 como orthogroup mixto y se generó un FASTA final específico mediante filtrado por anotación de producto y conservación del candidato de Ateles respaldado por homología.

## Limitaciones

- Ateles fusciceps no dispone de una anotación estructural GFF3 equivalente a la de las demás especies; por ello, su incorporación depende de modelos génicos disponibles y evidencia de homología.
- La alta similitud entre parálogos dificulta la asignación automática de genes pertenecientes a familias multigénicas.
- La selección definitiva de TRIM5 queda pendiente de una comparación adicional de los tres orthogroups candidatos.
- No se realizó durante esta semana una validación independiente sistemática mediante EggNOG o PANTHER; por tanto, no se considera parte de la evidencia final de ortología.
- La presencia de un orthogroup compartido no se interpreta automáticamente como evidencia suficiente de ortología uno-a-uno.

## Scripts finales conservados

Se conservaron únicamente los scripts utilizados en el flujo final de Semana 8:

- `scripts/build_reference_target_queries.py`
- `scripts/extract_ateles_full_proteome_v2.py`
- `scripts/filter_gff_to_genemodels.sh`
- `scripts/identify_ateles_target_genes_v2.sh`
- `scripts/rerun_identify_clean_queries.sh`
- `scripts/summarize_diamond_hits.py`
- `scripts/map_reference_targets_to_orthogroups.py`
- `scripts/assemble_target_gene_sets_v2.py`
- `scripts/disambiguate_tlr1_paralogs.sh`
- `scripts/check_apobec3g_paralog_purity.sh`

Se eliminaron scripts intermedios utilizados únicamente durante diagnóstico y prueba/error.

## Estado al cierre de Semana 8

- Proteoma completo de Ateles fusciceps: COMPLETADO
- OrthoFinder y orthogroups: COMPLETADO
- Integración de genes diana con orthogroups: COMPLETADO
- TLR1/TLR10: RESUELTO
- TRIM5 OG0001356: EXCLUIDO
- APOBEC3G OG0000063: IDENTIFICADO COMO MIXTO Y CURADO
- FASTA final APOBEC3G: 9 secuencias
- Matriz de cobertura génica: COMPLETADA previamente
- Selección final de TRIM5: PENDIENTE PARA SEMANA 9
- Validación EggNOG/PANTHER: NO REALIZADA SISTEMÁTICAMENTE

La Semana 8 queda cerrada metodológicamente, con TRIM5 explícitamente trasladado como decisión pendiente a Semana 9.
