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
