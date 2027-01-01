# dcj-study — reanálisis independiente de datos públicos de la ECJ

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22164909.svg)](https://doi.org/10.5281/zenodo.22164909)
[![CI](https://github.com/BlackYuriJDU/dcj-study/actions/workflows/ci.yml/badge.svg)](https://github.com/BlackYuriJDU/dcj-study/actions/workflows/ci.yml)
[![Python: 3.13](https://img.shields.io/static/v1?label=Python&message=3.13&color=007ec6&labelColor=555)](requirements.txt)
[![R: 4.5 · coloc · susieR](https://img.shields.io/static/v1?label=R&message=4.5%20%C2%B7%20coloc%20%C2%B7%20susieR&color=276dc3&labelColor=555)](.github/workflows/oraculo-r.yml)
[![Plataforma: Linux · GitHub Actions](https://img.shields.io/static/v1?label=Plataforma&message=Linux%20%C2%B7%20GitHub%20Actions&color=fe7d37&labelColor=555)](.github/workflows/ci.yml)
[![Licencia: MIT](https://img.shields.io/static/v1?label=Licencia&message=MIT&color=4c1&labelColor=555)](LICENSE)
[![Bioinformática: Genética estadística](https://img.shields.io/static/v1?label=Bioinform%C3%A1tica&message=Gen%C3%A9tica%20estad%C3%ADstica&color=4c1&labelColor=555)](docs/es/cientificos.md)
[![Datos: solo públicos](https://img.shields.io/static/v1?label=Datos&message=solo%20p%C3%BAblicos&color=4c1&labelColor=555)](docs/es/cientificos.md)
[![Reproducible: Sí](https://img.shields.io/static/v1?label=Reproducible&message=S%C3%AD&color=4c1&labelColor=555)](docs/es/desarrolladores.md)

[English](README.md) · [Português (Brasil)](README.pt-BR.md) · **Español**

> **La enfermedad de Creutzfeldt-Jakob esporádica (ECJ esporádica, sCJD)** es una enfermedad cerebral rara y mortal. Este repositorio revisa desde cero, de forma abierta, tres conjuntos de datos públicos sobre ella: el mayor estudio genético (GWAS GCST90001389), un estudio de expresión en el cerebro (GSE160208) y uno de microARN en sangre (GSE140069). Solo datos públicos y anonimizados; ningún paciente nuevo.

**Autor:** Arthur Araújo da Silva · investigador independiente · Brasil · [GitHub](https://github.com/BlackYuriJDU) · [ORCID](https://orcid.org/0009-0002-6850-5120)

> **Estado.** Borrador de preprint v0.5, sin revisión por pares. La corrección de la colocalización de STX6 (§4.6) fue verificada por tres implementaciones; falta la revisión de un genetista estadístico ([issue #5](https://github.com/BlackYuriJDU/dcj-study/issues/5)).

> **Uso de IA.** La mayor parte del código y del texto se escribió con ayuda de IA (Claude, de Anthropic), bajo la dirección del autor. Los resultados se comparan con R, SciPy y statsmodels en las pruebas, y diez análisis fueron rehechos a ciegas por un segundo sistema de IA ([`verificacao/`](verificacao/)). Eso comprueba la reproducibilidad; no sustituye la revisión humana.

**Empiece aquí:** [Hallazgos en una página](FINDINGS.md) (en inglés) · [Guía para revisores](REVIEW.md) (en inglés) · [Preguntas abiertas](OPEN_QUESTIONS.md) (en inglés) · [Cómo contribuir](CONTRIBUTING.md)

---

## Elige tu camino

| Eres… | Lee | Qué encuentras |
|---|---|---|
| Curioso, sin formación científica | [Guía para invitados](docs/es/invitados.md) | La historia en palabras sencillas, sin jerga |
| Científico o revisor | [Guía científica](docs/es/cientificos.md) | Datos, métodos, priors, sensibilidad, límites |
| Desarrollador o ingeniero | [Guía para desarrolladores](docs/es/desarrolladores.md) | El pipeline como código: arquitectura, pruebas, controles |

Las mismas tres guías existen en [English](docs/en/) y [Português](docs/pt-BR/).

## Resultado en 30 segundos

| Resultado | Valor |
|---|---|
| Variantes del GWAS analizadas | 6,314,492 (0 malformadas) |
| Loci publicados reproducidos | 3/3 — PRNP (p = 1.62×10⁻¹⁵), GAL3ST1 (6.18×10⁻¹⁰), STX6 (7.51×10⁻⁹) |
| Inflación genómica (λGC) | 1.0587; gradiente entre estratos de MAF 0.0156 |
| Fine-mapping de STX6 (masa del clúster líder, r² ≥ 0.8) | 98.1% (paneles ALL y EUR) |
| Colocalización STX6 × eQTL cerebral (5 cohortes; 2,009 muestras) | **PP.H4 = 0.98** con los priors por defecto de `coloc`; 0.83 con p12 = 1e-6 |
| Expresión cerebral (GSE160208) | 441 de 742 genes estimables con FDR < 0.05 |
| miARN en sangre (GSE140069) | 89 → 1 significativo tras ajustar por edad, sexo y RIN |
| Pruebas | 719 del núcleo (pruebas del censo en `research/censo/` contadas aparte), ninguna omitida en CI |

**Colocalización no es mediación.** PP.H4 = 0.98 respalda una variante causal compartida entre el riesgo de ECJ y la expresión de STX6, bajo un modelo de una sola variante causal. No demuestra que la expresión de STX6 cause la enfermedad, y reproduce —no descubre— lo que Jones et al. (2020) y Küçükali et al. (2025) ya publicaron.

## La corrección de noviembre de 2026

La v0.4 afirmaba que la señal de STX6 **no** colocalizaba con la expresión de STX6 en el cerebro (H3 ≈ 0.995). Era falso, y el error estaba en nuestro propio código: el término H4 se multiplicaba por p1·p2·p12 en lugar de p12. Corregido y comprobado variante por variante contra `coloc.abf` 5.2.3 de R, el resultado es PP.H4 = 0.98. Cada número que cambió aparece, antes y después, en [`CORRECOES.md`](CORRECOES.md) (en portugués). El repositorio conserva el error registrado a propósito.

## Ola 2 (diciembre de 2026, exploratoria)

Análisis nuevos posteriores a la v0.5, todavía fuera del preprint. Cada uno fue rehecho a ciegas por un segundo análisis independiente, que reprodujo los números, salvo estas partes de la fila de STX6, cuyas comprobaciones a ciegas siguen pendientes: la rejilla de 24 configuraciones de SuSiE y las simulaciones de poder de los conjuntos de Fairfax y Nedelec, y todo lo hecho con la segunda sonda. La comprobación de la sonda y la replicación en Kim-Hellmuth se rehicieron a ciegas y coincidieron ([`verificacao/07`](verificacao/07-stx6-kim-hellmuth/)).

| Pregunta | Respuesta | Informe |
|---|---|---|
| ¿La señal de PRNP va más allá del codón 129? | Sin segunda señal detectable: todo el locus se ajusta a un efecto solo genotípico del codón 129 (segundo SNP libre, p empírico 0,78) | [`research/onda2_prnp`](research/onda2_prnp/RELATORIO.md) |
| ¿La colocalización con eQTL de PRNP en tejidos periféricos indica mediación por la expresión? | No: allí el eQTL de PRNP es el propio haplotipo del codón 129; en el cerebro el codón 129 no es eQTL de PRNP | ídem |
| ¿Más expresión de PRNP en el cerebelo (variante independiente del 129) aumenta el riesgo? | Sin evidencia de aumento: OR 0,93 a 0,94 por DE, p 0,07 a 0,11 condicional al 129. Hipótesis, no hallazgo. La variante también baja genes vecinos (SLC23A2, RASSF2, PRND), así que el OR no puede leerse como efecto de la expresión de PRNP ([informe](research/onda3_prnp_vizinhos/RELATORIO.md)) | ídem |
| ¿La señal de riesgo en STX6 colocaliza con la expresión de STX6 en células mieloides? | En reposo, no (7 conjuntos, PP.H4 ≤ 0,14). El coloc de una señal sugería que sí en monocitos y macrófagos **estimulados** (dos estudios), con el alelo de riesgo **disminuyendo** STX6, lo opuesto al cerebro. Admitiendo varias señales por rasgo (SuSiE), solo los monocitos con LPS (un estudio) siguen colocalizando (PP.H4 0,96). Esto se mantiene en las 24 configuraciones de SuSiE probadas ([nota](research/onda2_stx6/nota/NOTA.md)), pero depende de la sonda del microarray: con la segunda sonda de STX6, el LPS 2 h no pasa en 6 de las 24 y el IFNγ 24 h pasa en todas. En un estudio independiente de monocitos (Kim-Hellmuth 2017, n 134), el alelo de riesgo también reduce STX6 tras LPS (z −2,64; los archivos no dicen la codificación del alelo, y la versión de los mismos datos en el eQTL Catalogue confirma el sentido), pero la colocalización queda sin respuesta allí (sin conjunto creíble; poder 0,43, fijado antes de leer los datos). El análisis condicional sugiere un eQTL de respuesta transitorio: quitada la señal del reposo, el efecto del líder no se detecta en reposo, es claro tras 2 h de LPS y menor (indistinguible de cero) a las 24 h (post hoc; la prueba sin condicionar, con regla fijada antes, es inconclusa, y la segunda sonda no lo respalda). Con un plan fijado antes de los datos, el sentido se replica en macrófagos de iPSC con LPS durante 6 h (n 188, z −3,74), pero la colocalización queda otra vez sin respuesta (PP.H4 0,77) ([informe](research/onda3_stx6_r8/RELATORIO.md)) | [`research/onda2_stx6`](research/onda2_stx6/RELATORIO.md) |

El análisis de células estimuladas se eligió después de ver Open Targets, así que es exploratorio; colocalización no es mediación.


## ¿Puede la genética elegir a quién proteger? (diciembre de 2026, aún sin verificación ciega)

Un cálculo de viabilidad, no un hallazgo biológico. Con los loci comunes conocidos (codón 129 de PRNP, STX6, GAL3ST1), el 1% con mayor riesgo genético tiene solo unas 2 veces el riesgo medio de sCJD (3 veces en el escenario más generoso; AUC 0,63). Un ensayo de prevención de 5 años reclutado por genotipo necesitaría más de un millón de participantes, aunque la intervención redujera el riesgo a la mitad. Dentro de los loci modelados, la prevención en la sCJD depende, por tanto, de un biomarcador preclínico o de una intervención muy segura. Estos loci no acotan el efecto de SNP comunes aún no descubiertos; un análisis posterior sí. Incluso una puntuación perfecta con todos los SNP comunes dejaría unos 195.000 participantes en ese ensayo de 5 años, en la más favorable de las cuatro estimaciones planificadas (97.000 con 10 años, sin descontar muertes por otras causas). En el mismo análisis, solo recuperamos la heredabilidad por SNP publicada (0,26) suponiendo ausencia de confusión: con el intercepto del LD score libre es 0,04 (EE 0,04). El LDSC de los propios autores da 0,18, sin informar el intercepto, y los datos públicos no resuelven la diferencia. Que el 0,26 esté en la escala observada es inferencia nuestra: el artículo original no lo dice ([informe](research/teto_herdabilidade/RELATORIO.md), en portugués, sin verificación ciega). Informe: [`research/teto_prevencao`](research/teto_prevencao/RELATORIO.en.md) (en [portugués](research/teto_prevencao/RELATORIO.md)).

## ¿Los biobancos ya guardan sangre de casos de sCJD poco antes del inicio? (diciembre de 2026, con verificación ciega)

Un cálculo de viabilidad con regla fijada de antemano ([plan](research/poder_preclinico/PLANO.md)). UK Biobank y China Kadoorie Biobank juntos (cerca de 1 millón de personas con sangre guardada) deberían tener solo unos 6 casos de sCJD con muestra tomada hasta 2 años antes del inicio (unos 17 hasta 5 años), aun con supuestos generosos. La predicción del modelo para UK Biobank (43 muertes por sCJD hasta agosto de 2024) concuerda con las 52 muertes por cualquier forma de CJD que lista el biobanco. La ventana de 2 años queda muy por debajo del umbral fijado de 20 casos (la de 5 años queda en el límite: 21 en el peor caso): según la regla, este análisis sale de estos dos biobancos y pasa a ser colaboración en un consorcio de varios. Es un recuento de casos, no un cálculo de potencia para un biomarcador específico, y la ventana útil en sangre es desconocida. Una reimplementación ciega independiente reprodujo todos los números ([`verificacao/09-poder-preclinico`](verificacao/09-poder-preclinico/)); también señaló que, si una señal en sangre apareciera 10 años antes del inicio, los dos biobancos tendrían unos 40,7 casos y la conclusión dejaría de valer. Un grupo de UCL ya estudia las muertes por sCJD de UK Biobank. Informe: [`research/poder_preclinico`](research/poder_preclinico/RELATORIO.md) (en portugués).

## Cómo reproducirlo

Python 3.12+ y cerca de 1 GB de disco.

```bash
git clone https://github.com/BlackYuriJDU/dcj-study.git && cd dcj-study
make install                 # .venv + requirements.txt con versiones fijadas
make test                    # 719 pruebas + pruebas del censo; el CI falla si alguna se omite
make dados-gwas              # descarga el GWAS (188 MB) y verifica el MD5
make relatorios-offline      # análisis de cerebro y sangre, sin red
make relatorios-gwas         # control de calidad del GWAS y colocalización
```

Los detalles, incluidos los pasos que necesitan red, están en la [guía para desarrolladores](docs/es/desarrolladores.md).

## Qué demuestra este proyecto

Para quien evalúa el trabajo, no solo la biología:

- **Reproducibilidad como contrato.** Cada número principal lo recalcula una prueba; un registro de evidencias que falla cerrado (`corpus/`) une cada afirmación a un archivo, una línea y un SHA-256.
- **Estadística desde los principios.** El núcleo estadístico (`pipeline/lib/`) es Python solo con la biblioteca estándar, contrastado con `coloc` de R, SciPy y statsmodels.
- **Autocorrección pública.** Una conclusión publicada errónea se detectó, corrigió, reverificó y documentó, en lugar de sustituirse en silencio.
- **Alcance honesto.** Cada resultado dice lo que no demuestra.

## Mapa del repositorio

| Ruta | Contenido |
|---|---|
| `preprint/` | Manuscrito (v0.5, en inglés) y PDF |
| `pipeline/lib/` | Núcleo estadístico: colocalización, armonización, OLS, acceso a GWAS/eQTL |
| `pipeline/scripts/` | Scripts de análisis, QC, figuras y PDF |
| `pipeline/reports/` | Informes con todos los números intermedios, y figuras |
| `pipeline/data/` | Datos derivados pequeños, procedencia y checksums |
| `tests/` | Pruebas que recalculan los resultados principales |
| `corpus/` | Registro de evidencias: estudios, afirmaciones, evidencias, números, manifiesto |
| `docs/` | Las tres guías de lectura, en tres idiomas |
| `research/` | Estado del arte, notas de literatura y análisis de la ola 2 (`onda2_*`) |
| `auditoria/` | Dosier de la auditoría de noviembre de 2026 |
| `CORRECOES.md` | Correcciones v0.4 → v0.5 con valores de antes y después |

El código y los nombres de archivo están en portugués; las guías explican cada pieza.

## Datos

- **GWAS:** GCST90001389 (GWAS Catalog; 4,110 casos / 13,569 controles; 6,314,492 variantes; GRCh37). MD5 `071790d80ccae0b41adabc7e0eefbf53`.
- **Expresión cerebral:** GSE160208 (GEO; 47 muestras; panel NanoString de 800 genes).
- **miARN en sangre:** GSE140069 (GEO; 57 casos, 48 controles).
- **eQTL:** eQTL Catalogue release 8 (GTEx DLPFC/cerebelo — archivos del release 7, GTEx v8; ver `relatorio_conferencia_n_qtl_gwas.md` —, CommonMind, ROSMAP, BrainSeq), SHA-256 en `pipeline/data/proveniencia_qtl.tsv`.
- **LD:** 1000 Genomes fase 3, vía Ensembl REST.

## Cita, licencia, ética

- **Cita** mediante [`CITATION.cff`](CITATION.cff). El DOI-concepto [10.5281/zenodo.22164909](https://doi.org/10.5281/zenodo.22164909) siempre apunta a la versión más reciente; el DOI de versión de la v0.5.4 es [10.5281/zenodo.25620067](https://doi.org/10.5281/zenodo.25620067).
- **Licencia:** MIT para código y documentación ([`LICENSE`](LICENSE)).
- **Ética:** investigación computacional solo con datos públicos y anonimizados. Nada aquí es consejo médico; para decisiones médicas, consulte a un neurólogo.

## Contacto

[Issues](https://github.com/BlackYuriJDU/dcj-study/issues) · [GitHub](https://github.com/BlackYuriJDU)
