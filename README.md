
# Análisis de redes de proteínas asociadas a HP:0012347

## Descripción

Proyecto de Biología de Sistemas centrado en el estudio
de los genes asociados al fenotipo HP:0012347
(Abnormal protein N-linked glycosylation).

El objetivo es caracterizar la organización de las
asociaciones funcionales entre proteínas relacionadas
con alteraciones de la N-glicosilación.

## Datos utilizados

- Fuente de genes: Human Phenotype Ontology (HPO).
- Fenotipo: HP:0012347.
- Genes asociados: 50.
- Base de datos de asociaciones: STRING v12.5.
- Organismo: Homo sapiens (taxón 9606).
- Umbral principal de confianza: 800.
- Red resultante: 41 nodos, 106 aristas y 3 componentes
  conexas.

## Análisis realizados

1. Construcción de la red de asociaciones proteicas.
2. Detección de comunidades mediante Louvain.
3. Enriquecimiento funcional con Gene Ontology.
4. Caracterización topológica y dispersión del grado.
5. Análisis de centralidades y proteínas puente.
6. Sensibilidad a los umbrales STRING 600, 800 y 900.
7. Comparación con 1000 redes aleatorizadas que
   conservan la secuencia de grados.
8. Análisis de robustez mediante eliminación individual
   y acumulativa de nodos.

## Código

El análisis de comunidades y enriquecimiento funcional
se encuentra en:

- `code/analisis_hpo.R`

Las ampliaciones topológicas y estructurales están en:

- `code/analisis_avanzado/01_construir_red.R`
- `code/analisis_avanzado/02_topologia_dispersion.R`
- `code/analisis_avanzado/03_centralidades.R`
- `code/analisis_avanzado/04_sensibilidad_umbral.R`
- `code/analisis_avanzado/05_redes_aleatorizadas.R`
- `code/analisis_avanzado/06_robustez_red.R`

## Requisitos

El proyecto utiliza R y los siguientes paquetes:

- `igraph`: construcción y análisis de redes.
- `STRINGdb`: obtención de asociaciones proteicas.
- `clusterProfiler`: enriquecimiento funcional.
- `org.Hs.eg.db`: anotación de genes humanos.
- `enrichplot`: visualización del enriquecimiento.

Para instalar los paquetes desde R:

```r
install.packages(c("igraph", "BiocManager"))

BiocManager::install(c(
  "STRINGdb",
  "clusterProfiler",
  "org.Hs.eg.db",
  "enrichplot"
))
```

La instalación requiere conexión a Internet.

Los análisis se desarrollaron en R 4.6.1.
Para reproducirlos se recomienda utilizar una
versión compatible de R y Bioconductor.


## Ejecución del análisis avanzado

Situarse en la raíz del repositorio y ejecutar
los scripts en orden:

```bash
Rscript code/analisis_avanzado/01_construir_red.R
Rscript code/analisis_avanzado/02_topologia_dispersion.R
Rscript code/analisis_avanzado/03_centralidades.R
Rscript code/analisis_avanzado/04_sensibilidad_umbral.R
Rscript code/analisis_avanzado/05_redes_aleatorizadas.R
Rscript code/analisis_avanzado/06_robustez_red.R
```

Los resultados generados se almacenan en:

`results/analisis_avanzado/`

Los scripts producen métricas, tablas CSV y figuras PDF.

Los resultados intermedios están excluidos del control
de versiones. Las figuras finales utilizadas en el
artículo se incluyen para facilitar su compilación.

## Compilación del artículo

Desde la raíz del repositorio:

```bash
cd report
pdflatex -interaction=nonstopmode -halt-on-error report.tex
bibtex report
pdflatex -interaction=nonstopmode -halt-on-error report.tex
pdflatex -interaction=nonstopmode -halt-on-error report.tex
```

El documento generado es `report/report.pdf`.

## Limitaciones

Las asociaciones de STRING no representan
necesariamente interacciones físicas directas.

Los resultados dependen del umbral de confianza
seleccionado. Los modelos nulos conservan los
grados, pero no necesariamente la fragmentación
de la red original.

La importancia topológica de una proteína no
demuestra su esencialidad biológica ni establece
una relación causal con el fenotipo.


## Obtención de datos y reproducibilidad

No es necesario descargar manualmente la lista de genes
del fenotipo HP:0012347.

El script `01_construir_red.R` obtiene los genes
mediante la API de Human Phenotype Ontology y utiliza
STRINGdb v12.5 para construir la red de asociaciones.

Este primer script genera los archivos de entrada
necesarios para los análisis posteriores, entre ellos
`genes_hpo.tsv` y `red_hpo.rds`.

Por tanto, los seis scripts de análisis avanzado deben
ejecutarse en el orden indicado anteriormente, desde
la raíz del repositorio.

La ejecución inicial requiere conexión a Internet.
Los resultados pueden variar si las anotaciones de HPO
o los datos externos cambian con el tiempo.

Los archivos CSV y RDS generados no se incluyen en el
repositorio, pero pueden regenerarse mediante los
scripts. Las figuras PDF utilizadas en el artículo
sí se incluyen para permitir su compilación.
