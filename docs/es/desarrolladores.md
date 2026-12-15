# Guía para desarrolladores

[English](../en/developers.md) · [Português](../pt-BR/desenvolvedores.md) · **Español** · [← volver al README](../../README.es.md) · otras guías: [científicos](cientificos.md), [invitados](invitados.md)

Esta guía traduce la ciencia a código: qué se ejecuta, en qué orden, cómo se protege cada número y por dónde empezar a leer. El código y los nombres de archivo están en portugués; esta página los explica.

## 1. El proyecto como sistema

```text
datos públicos (GWAS Catalog, GEO, eQTL Catalogue, Ensembl REST)
        │  descarga + checksum (MD5 / SHA-256)
        ▼
pipeline/lib/        funciones puras, solo biblioteca estándar
        │  importadas por
        ▼
pipeline/scripts/    un script por análisis → escribe un informe Markdown
        │
        ▼
pipeline/reports/    cada número intermedio, legible por personas
        │  citados por
        ▼
preprint/ · README · corpus/   textos que citan números
        ▲
        │  verificados por
tests/ (pytest) + corpus/validation/*.mjs (Node)  ── se ejecutan en CI en cada push
```

La regla de diseño: **un número escrito en un texto debe poder recalcularse con código, y una prueba debe fallar si ambos se separan.**

## 2. Glosario: ciencia → código

| Concepto | Código |
|---|---|
| Factor de Bayes aproximado de Wakefield | `log_abf(beta, se, w)` en `pipeline/lib/coloc_abf.py` |
| Posteriores de colocalización H0…H4 | `combinar(l1, l2, p1, p2, p12)` / `coloc(traco1, traco2, ...)` |
| Priors por defecto | `PRIORS_PADRAO = (1e-4, 1e-4, 1e-5)` |
| Sensibilidad a los priors | `sensibilidade_p12(...)`, `sensibilidade_w(...)` |
| Conjunto creíble | `conjunto_credivel(snp_pp, cobertura=0.95)` |
| Armonización de alelos | `casar_com_gwas(...)` en `pipeline/lib/harmoniza.py` |
| Mínimos cuadrados ordinarios | `pipeline/lib/ols.py` |
| Acceso a GWAS / eQTL con checksums | `pipeline/lib/gwas_fonte.py`, `pipeline/lib/fontes_qtl.py` |

El corazón de la colocalización, completo (todo en escala logarítmica para evitar desbordamientos):

```python
def log_abf(beta, se, w):                 # Wakefield (2009)
    v = se * se
    r = w / (w + v)
    z = beta / se
    return 0.5 * (math.log1p(-r) + r * z * z)

def combinar(l1, l2, p1, p2, p12):        # = coloc:::combine.abf
    soma = [a + b for a, b in zip(l1, l2)]
    ls1, ls2, ls12 = logsum(l1), logsum(l2), logsum(soma)
    lh = [0.0,
          math.log(p1) + ls1,
          math.log(p2) + ls2,
          math.log(p1) + math.log(p2) + logdiff(ls1 + ls2, ls12),
          math.log(p12) + ls12]           # p12, NO p1·p2·p12 (el error de la v0.4)
    den = logsum(lh)
    return [math.exp(x - den) for x in lh]
```

Existe exactamente una implementación; una prueba falla si algún script define su propia copia.

## 3. Cómo ejecutarlo

```bash
make install            # python3 -m venv .venv && pip install -r requirements.txt
make test               # pytest tests/ -q -rs  (387 pruebas + pruebas del censo)
make dados-gwas         # obter_gwas.py: descarga de 188 MB, verificación MD5
make relatorios-offline # solo datos versionados, sin red
make relatorios-gwas    # necesita el archivo del GWAS, sin red
make relatorios-rede    # necesita el GWAS y red (Ensembl REST, NCBI)
make corpus             # controles del registro de evidencias (Node)
make aceite             # controles de aceptación externos (pipeline/acceptance/registry.json)
```

| Objetivo | Red | Genera |
|---|---|---|
| `relatorios-offline` | no | informes de GSE160208, GSE140069 y cerebro–sangre, figuras |
| `relatorios-gwas` | no | QC, clumping ciego, colocalización (cohorte única, meta, sQTL), figuras |
| `relatorios-rede` | sí | fine-mapping (ALL y EUR), control del desplazamiento entre builds, contraste con R |

Dependencias fijadas (`requirements.txt`): openpyxl, matplotlib, reportlab, pysam, pytest, numpy, scipy, statsmodels. El núcleo estadístico no necesita ninguna; SciPy y statsmodels son implementaciones de referencia usadas por las pruebas.

## 4. Cómo se protegen los números

1. **Pruebas unitarias** verifican las matemáticas de tres formas: casos sintéticos frente a la enumeración explícita de todas las configuraciones causales, un oráculo con el `SNP.PP.H4` por variante que devolvió `coloc.abf` 5.2.3 de R para las 390 variantes de STX6, y anclas numéricas de la auditoría de noviembre de 2026.
2. **Pruebas de reproducibilidad** vuelven a ejecutar los análisis y los comparan con los informes.
3. **Pruebas de texto** (`tests/test_textos.py`, `tests/test_consistencia_docs.py`) leen el manuscrito, los README y `CITATION.cff`, y fallan si desaparece un número principal, un DOI o una salvedad obligatoria, o si vuelve una afirmación retirada.
4. **Registro de evidencias** (`corpus/`): cada afirmación apunta a registros de evidencia (`corpus/evidence/evidence.jsonl`) con archivo, línea y SHA-256. `node corpus/validation/validate.mjs` falla cerrado ante cualquier discrepancia; `make_release.mjs --check` falla si hay desvío del manifiesto de release.
5. **CI** (`.github/workflows/ci.yml`, Python 3.13): instala las dependencias fijadas, ejecuta pytest y los dos controles en Node, y falla si se omite alguna prueba.
6. **Censo Público de la sCJD** (`research/censo/`): cada pull request de dataset solo puede tocar `research/censo/<ACC>/` y `tests/test_censo_<ACC>.py`; `python3 -I research/censo/scripts/gate_censo.py --acc <ACC>` ejecuta toda la suite sin omisiones, los validadores del corpus, la verificación del catálogo y la allowlist. Los planes quedan congelados por SHA-256 en `research/censo/PLANO.md`. Las pruebas del censo se cuentan aparte de las 387 pruebas del núcleo. Ver [`research/censo/README.md`](../../research/censo/README.md).

## 5. Estructura del repositorio

| Ruta | Función |
|---|---|
| `pipeline/lib/` | Biblioteca central (`coloc_abf`, `harmoniza`, `ols`, `stats_core`, `gwas_fonte`, `fontes_qtl`) |
| `pipeline/scripts/` | Puntos de entrada: `qc_gwas_*`, `clumping_descoberta`, `coloc_*`, `finemap_*`, `analise_*`, `gera_figuras*`, `gera_preprint_pdf` |
| `pipeline/reports/` | Informes Markdown generados y `figuras/` |
| `pipeline/data/` | Datos derivados pequeños, tablas de procedencia, checksums |
| `pipeline/acceptance/` | Controles de aceptación deterministas que cualquier sesión puede repetir |
| `tests/` | 11 módulos de pytest |
| `corpus/` | Estudios, afirmaciones, hallazgos, evidencias, `numbers.json`, manifiesto de release, validadores |

## 6. Cómo contribuir

- Crea una rama desde `main`; mantén `make test` y `make corpus` en verde; ninguna prueba omitida.
- Un cambio que altere un número reportado debe actualizar, en el mismo pull request, el informe, el texto que lo cita y el hash de la evidencia (`python pipeline/scripts/rehash_evidence.py` para simular, `--write` para aplicar; se niega a recalcular el hash de una línea que ya no contiene su valor).
- Los hallazgos abiertos de la revisión automática se clasifican en la [issue #6](https://github.com/BlackYuriJDU/dcj-study/issues/6).
