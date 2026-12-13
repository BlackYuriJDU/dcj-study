# Guía científica

[English](../en/scientists.md) · [Português](../pt-BR/cientistas.md) · **Español** · [← volver al README](../../README.es.md) · otras guías: [desarrolladores](desarrolladores.md), [invitados](invitados.md)

Esta guía resume el diseño, los métodos y los límites del reanálisis. El texto de referencia es el manuscrito, [`preprint/manuscrito_preprint.md`](../../preprint/manuscrito_preprint.md) (v0.5, en inglés); cada número de abajo lo recalcula una prueba en [`tests/`](../../tests/).

## 1. Pregunta y alcance

¿Pueden las estadísticas resumidas depositadas del mayor GWAS de ECJ esporádica, y dos conjuntos de expresión asociados, verificarse de principio a fin por alguien ajeno al consorcio, con cada paso inferencial reimplementado y contrastado con una implementación de referencia?

Es una **auditoría y reproducción**, no un estudio de descubrimiento. La relación entre la expresión de STX6 y el riesgo la establecieron Jones et al. (2020) y Küçükali et al. (2025); no se afirma novedad.

## 2. Datos

| Conjunto | Fuente | Diseño | Notas |
|---|---|---|---|
| GWAS GCST90001389 | GWAS Catalog | 4,110 casos / 13,569 controles; 6,314,492 variantes; GRCh37 | Estadísticas resumidas de la fase de descubrimiento; MD5 `071790d80ccae0b41adabc7e0eefbf53` |
| GSE160208 | GEO | 47 muestras de cerebro; panel NanoString de 800 genes | Panel de neuroinflamación por región |
| GSE140069 | GEO | 57 casos, 48 controles; miARN de sangre total | Edad, sexo y RIN disponibles como covariables |
| eQTL cerebral | eQTL Catalogue release 8 | GTEx (DLPFC, cerebelo; los metadatos r8 dicen v10, pero los archivos hoy en el FTP son los del release 7, GTEx v8, con 175 y 209 donantes), CommonMind, ROSMAP, BrainSeq; 2,009 muestras | SHA-256 por archivo en `pipeline/data/proveniencia_qtl.tsv` |
| Referencia de LD | 1000 Genomes fase 3: Ensembl REST (paneles ALL y EUR) y VCF fase 3 (503 EUR, GRCh37) | 390 variantes del locus STX6 (388 en el panel VCF) | Ensembl REST: agrupar variantes en la masa creíble por clúster. VCF EUR: matriz de LD del fine-mapping de múltiples señales (SuSiE-RSS + `coloc.susie`) |

## 3. Métodos

**QC del GWAS.** Lectura registro a registro (0 registros malformados), normalización de alelos, cribado de significación genómica, λGC global y por intervalo de frecuencia del alelo menor (MAF).

**Descubrimiento ciego de loci.** Barrido del genoma con p < 1e-5 seguido de clumping voraz por distancia (±500 kb alrededor de cada líder), sin pistas de dónde buscar; los loci conocidos solo se comprueban después. Así se prueba la sensibilidad del pipeline en lugar de confirmar loci conocidos de forma circular.

**Fine-mapping (aproximación).** Factores de Bayes aproximados de Wakefield por variante, con varianza del prior W = 0.04 en log(OR); posteriores regionales πᵢ ∝ ABFᵢ. Sin genotipos, se reporta **masa creíble por clúster**: la masa posterior del conjunto de variantes con r² ≥ 0.8 respecto al líder regional, con LD de 1000G ALL y EUR.

**Colocalización.** Modelo de `coloc.abf` (Giambartolomei et al. 2014), reimplementado en [`pipeline/lib/coloc_abf.py`](../../pipeline/lib/coloc_abf.py) y contrastado variante por variante con `coloc` 5.2.3 de R.

- Priors: p1 = p2 = 1e-4, p12 = 1e-5 (valores por defecto del paquete).
- Priors de efecto: W = 0.2² para el GWAS caso-control; W = (0.15·sdY)² para el eQTL cuantitativo, sdY = 1.
- Armonización por posición **y** por ambos alelos; las variantes que solo coincidirían en la hebra complementaria se excluyen y se cuentan. Las variantes palindrómicas (A/T, C/G) se mantienen y se cuentan (59 de las 390 emparejadas), suponiendo que ambas fuentes usan la hebra directa.
- eQTL: metaanálisis de efectos fijos por inverso de la varianza entre las cinco cohortes, restringido a variantes presentes en al menos tres conjuntos; 390 variantes coincidieron con el GWAS en ambos alelos.

**Análisis de expresión.** GSE160208: prueba t de Welch por gen en corteza frontal, FDR de Benjamini–Hochberg sobre el conjunto declarado de genes estimables. GSE140069: modelo solo con grupo frente a modelos ajustados por edad, sexo e integridad del ARN (RIN), con control de inflación de la varianza.

## 4. Resultados

| Análisis | Resultado |
|---|---|
| Loci | PRNP chr20:4,672,307 (p = 1.62×10⁻¹⁵); GAL3ST1 chr22:30,950,360 (p = 6.18×10⁻¹⁰); STX6 chr1:180,961,245 (p = 7.51×10⁻⁹) |
| Variante índice | rs3747957 recuperada en su valor publicado (p = 9.74×10⁻⁹, β = −0.148) |
| Inflación | λGC = 1.0587; rango entre estratos de MAF 0.0156 |
| Clumping ciego | 3/3 loci conocidos redescubiertos sin pistas |
| Fine-mapping de STX6 | 90.5% de la masa regional en el clúster líder con r² ≥ 0.8 (ALL y EUR) |
| eQTL de STX6 | Variante líder con p = 7.60×10⁻⁴⁷ en el metaanálisis; 89% de concordancia de dirección |
| Colocalización | PP.H4 = 0.9796, PP.H3 = 0.0204 (n = 390 variantes) |
| sQTL | Ningún cis-sQTL significativo para STX6 en ninguna cohorte: un límite de lo detectable, no evidencia de ausencia |
| GSE160208 | 441 de 742 genes estimables con FDR < 0.05 |
| GSE140069 | 89 miARN con FDR significativo sin ajuste → 1 tras edad, sexo y RIN; solo edad: 92 → 4 |

### Sensibilidad de PP.H4 a p12

p12 es el único prior que separa H4 de H3.

| p12 (p1 = p2 = 1e-4) | p12/(p1·p2) | PP.H3 | PP.H4 |
|---|---|---|---|
| 1e-5 (por defecto) | 1000 | 0.0204 | 0.9796 |
| 5e-6 | 500 | 0.0400 | 0.9600 |
| 1e-6 | 100 | 0.1723 | 0.8277 |

La región está en LD casi perfecto. Si las 390 variantes fueran intercambiables, el cociente H4/H3 a priori sería ≈ 2.6; el cociente a posteriori es ≈ 48. Parte de la separación viene del prior; los datos la amplían unas 19 veces.

## 5. Interpretación

- **Colocalización no es mediación.** PP.H4 respalda una variante causal compartida bajo un modelo de una sola variante causal. No sitúa la expresión de STX6 en la vía causal.
- **Este análisis no decide el gen diana.** En Open Targets Platform (versión de datos 26.12), el mismo conjunto creíble del GWAS también colocaliza con eQTL cerebrales del gen vecino KIAA1614 (H4 ≈ 0.97), y las puntuaciones locus-to-gene favorecen a STX6 (0.47) sobre KIAA1614 (0.15). Compartir la variante con la expresión de un gen no excluye a otro. Con el mismo pipeline, los mismos conjuntos y los mismos priors que STX6, el meta-eQTL de KIAA1614 apunta a otra variante (H3 = 0.9997, H4 = 4×10⁻⁶); solo GTEx v10 DLPFC por sí solo da H4 = 0.81. Admitiendo varias señales por rasgo (SuSiE-RSS + `coloc.susie`, LD de referencia 1000G EUR; `relatorio_coloc_susie_stx6.md`), el eQTL de KIAA1614 tiene cuatro conjuntos creíbles y ninguno colocaliza con el GWAS (H4 máximo = 0.0101 con p12 = 5×10⁻⁶, el valor por defecto de `coloc.susie`; 0.0200 con p12 = 10⁻⁵), mientras que STX6 mantiene una señal por rasgo y H4 = 0.96 (0.98 con p12 = 10⁻⁵). Los datos apuntan a STX6, no a KIAA1614; el LD de referencia puede crear u ocultar señales, y solo el LD de la propia muestra cerraría la pregunta.
- La caída de 89 a 1 en GSE140069 indica que la señal sin ajuste está en gran parte confundida por la edad; no mide una proporción del efecto atribuible a la edad.

## 6. La corrección v0.4 → v0.5

La v0.4 reportaba H3 ≈ 0.995 (sin colocalización). Dos copias de la misma combinación errónea multiplicaban el término H4 por p1·p2·p12 en lugar de p12 (un factor de 10⁻⁸ con los priors por defecto); el ABF también usaba √r en lugar de √(1−r), y el prior de efecto estaba mal descrito. Corregido, el resultado es PP.H4 = 0.98. Los valores de antes y después de cada número afectado están en [`CORRECOES.md`](../../CORRECOES.md) (en portugués); el contraste con R está en [`pipeline/reports/relatorio_validacao_coloc_R.md`](../../pipeline/reports/relatorio_validacao_coloc_R.md).

## 7. Limitaciones

- Solo estadísticas resumidas. El fine-mapping de múltiples señales (SuSiE-RSS) usa LD de referencia (503 europeos de 1000G), no de la propia muestra; la discordancia entre z y LD puede crear u ocultar señales (λ = 0.004 en el GWAS, 0.095 en el meta-eQTL de STX6). Encontrar una sola señal en el GWAS no excluye una 2ª señal débil: en simulación (ruido alrededor de un z marginal esperado de 3, 4, 5 y 6; los conteos no están condicionados al z observado), SuSiE-RSS encuentra la 2ª señal junto a la del líder en 25, 63, 112 y 141 de 200 veces (`relatorio_poder_segundo_sinal_stx6.md`; una verificación ciega en R dio 37, 67, 111 y 149).
- `coloc.abf` supone como máximo una variante causal por rasgo; `coloc.susie` (issue #10) relaja esto y da H4 = 0.96 para STX6, pero depende del LD de referencia.
- Sin las 59 variantes palindrómicas, el PP.H4 queda en 0,981 (0,836 con p12 = 10⁻⁶): el resultado no depende de ellas (`relatorio_coloc_meta_stx6.md`).
- Los dos tejidos de GTEx comparten donantes. La cuadrícula discreta evaluó independencia, ρ estimado = 0,26, 0,50, 0,90, 0,97 y la prueba de estrés 0,99, además de los análisis con un solo tejido. En los puntos probados hasta 0,97, PP.H4 se mantiene en 0,979 o más; con un solo tejido GTEx queda entre 0,9795 y 0,9796; con ρ = 0,99 baja a 0,5973. La cuadrícula no demuestra resultados para todos los valores intermedios ni establece un umbral continuo entre 0,97 y 0,99. El ρ = 0,26 estimado procede de un subconjunto de variantes nulas seleccionado por sus propios valores z y puede estar sesgado; debe tratarse como un escenario de sensibilidad, no como una estimación definitiva de la correlación real de los errores (`relatorio_coloc_meta_stx6.md`).
- Tejido adulto en bulk (DLPFC, cerebelo) aproxima, pero no es, el tejido afectado en la ECJ.
- GWAS de ascendencia europea. El GWAS chino de ECJ esporádica de 2026 (143 casos, 301 controles; Alzheimer's & Dementia, doi:10.1002/alz.71999) es mucho menor y solo reportó loci sugestivos, así que una replicación entre ascendencias aún no tiene potencia suficiente: la potencia para los efectos europeos de STX6 y GAL3ST1 es de 0,15 a 0,22 (bilateral, α = 0,05, con frecuencias supuestas, porque las de Asia oriental no están disponibles), y el artículo reporta p = 0,58 en ambos (`relatorio_gwas_chines.md`).
- Autor único; sin revisión por pares.

## 8. Puntos abiertos de revisión

Seguidos en la [issue #5](https://github.com/BlackYuriJDU/dcj-study/issues/5): elección de priors, solapamiento de donantes en el metaanálisis, el desplazamiento constante GRCh38→GRCh37 (−30,864 pb, validado en `relatorio_validacao_offset_genomico.md`), `coloc.susie`, redacción y un job opcional de CI con `coloc` 5.2.3 de R. Los comentarios de genetistas estadísticos son bienvenidos como issues.

## Referencias principales

1. Jones E, Hummerich H, Viré E, et al. Identification of novel risk loci and causal insights for sporadic Creutzfeldt–Jakob disease. *Lancet Neurol* 2020. doi:10.1016/S1474-4422(20)30273-8
2. Küçükali F, Hill E, Watzeels T, et al. Multiomic analyses direct hypotheses for Creutzfeldt–Jakob disease risk genes. *Brain* 2025. doi:10.1093/brain/awaf032
3. Giambartolomei C, Vukcevic D, Schadt EE, et al. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. *PLoS Genet* 2014. doi:10.1371/journal.pgen.1004383
4. Wakefield J. Bayes factors for genome-wide association studies: comparison with P-values. *Genet Epidemiol* 2009.

La lista completa está en el manuscrito.
