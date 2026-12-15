# Censo Público da sCJD — dados públicos de doença de Creutzfeldt-Jakob esporádica

**Missão.** Inventariar, triar e reanalisar de forma auditável os dados públicos de sCJD humana, com **cobertura declarada**: o censo diz o que buscou, onde, quando, com quais queries e o que ficou de fora. Ele **não** afirma ter coberto "100%" dos dados existentes; afirma ter coberto o que as queries congeladas de [`BUSCA.md`](BUSCA.md) retornaram, mais o catálogo local de origem.

Tudo aqui segue o [`PROTOCOLO.md`](PROTOCOLO.md). O PR 0 (`censo/00-fundacao`) fundou o censo: catálogo, triagem, atlas de metadados e planos pré-registrados, sem baixar dado de análise. Os PRs 1, 2 e 3b analisaram GSE124571, GSE214373 e GSE214374, cada um com plano congelado antes do download. O PR 4 consolidou os resultados.

**Resultado em uma frase:** a direção do VPS35 em GSE124571 se reproduz. O escore da assinatura de tráfego vesicular não é detectado em GSE214373 (5 × 9) e é detectado em GSE214374, mas sem replicação independente (14 dos 20 doadores são os mesmos) e sem detecção quando se ajusta por idade. Detalhes, limites e o que não se pode afirmar: [`SINTESE.md`](SINTESE.md).

## Arquivos

| Arquivo | O que é |
|---|---|
| [`SINTESE.md`](SINTESE.md) | Síntese do censo (PR 4): cobertura declarada, resultados, o que não se pode afirmar |
| [`PROTOCOLO.md`](PROTOCOLO.md) | Regras estatísticas, Trilho A (confirmatório), Trilho B (exploração controlada), taxonomia de impacto, parada e zero-conflito |
| [`CATALOGO.json`](CATALOGO.json) | Uma entrada por acesso do catálogo local (`research/catalogo_datasets_prionicas_CJD.md`), com `formato`, `classe` e `status` separados |
| [`ATLAS_METADADOS.tsv`](ATLAS_METADADOS.tsv) | Metadados públicos por grupo de amostras (nível série neste PR; nível amostra entra no PR de cada dataset) |
| [`BUSCA.md`](BUSCA.md) | Queries congeladas (GEO, ENA, GWAS Catalog, PRIDE) e o que ficou fora |
| [`TRIAGEM.md`](TRIAGEM.md) | Classes B/C, fora de escopo e motivo |
| [`IMPACTO.md`](IMPACTO.md) | Registro de impacto (taxonomia do protocolo) |
| [`ACHADOS_NAO_PRE_ESPECIFICADOS.md`](ACHADOS_NAO_PRE_ESPECIFICADOS.md) | Registro do Trilho B |
| [`planos/GSE124571.md`](planos/GSE124571.md) | Plano pré-registrado do piloto |
| [`planos/GSE214373.md`](planos/GSE214373.md) | Plano pré-registrado da validação cruzada da assinatura congelada |
| [`planos/GSE214374.md`](planos/GSE214374.md) | Plano pré-registrado do pseudobulk por doador do snRNA-seq (PR 3a) |
| [`TRIAGEM_FINAL.md`](TRIAGEM_FINAL.md) | Triagem final dos condicionais (PR 3a): GSE214374 com plano; PXD050656 fora de escopo (ovelha) |
| `GSE124571/`, `GSE214373/`, `GSE214374/` | Um diretório por dataset analisado: `RELATORIO.md`, `ACHADOS.md`, `ATLAS.tsv`, `dados/` com sha256, `scripts/`, `resultados/` |
| `scripts/verifica_catalogo.py` | Set-diff catálogo local × `CATALOGO.json` + validação do atlas; sem rede |
| `scripts/gate_censo.py` | Gate de PR: pytest sem skip, validadores do corpus, catálogo, `git status` limpo, diff só na allowlist |
| `scripts/atualiza_catalogo.py` | Busca de atualização nos repositórios; exige `--rede` e nunca roda em teste |

## Como rodar

```bash
python3 -I research/censo/scripts/verifica_catalogo.py
```

```bash
python3 -I research/censo/scripts/gate_censo.py --perfil fundacao
```

```bash
python3 -I research/censo/scripts/gate_censo.py --acc GSE124571
```

O gate de um PR de dataset usa `--acc <ACC>`: a allowlist passa a ser só `research/censo/<ACC>/` e `tests/test_censo_<ACC>.py`.

## Estado da cobertura (PR 0, atualizado no PR 4)

- 25 linhas no catálogo local (20 na tabela principal + 5 no adendo); `A1` duplica `GCST90001389` (linha 5) e é deduplicada.
- A linha 6 junta três acessos (GSE214373, GSE214374 e a supersérie GSE214376), que entram separados: **26 entradas** em `CATALOGO.json`.
- Classes: **A 7 / B 9 / C 10** (`CATALOGO.json`, campo `classe`; no PR 0 eram A 6 / B 11 / C 9, e o PR 4 passou GSE214374 para A e PXD050656 para C). Classe B/C e fora de escopo: [`TRIAGEM.md`](TRIAGEM.md).
- PRJEB57720 (WGS, 150–250 GB FASTQ) saiu da classe A: classe C, status `inviavel_recursos` (excede 30 GB de disco e 16 GB de RAM da VM de nuvem, exige ferramentas fora de `requirements.txt`; sem gasto autorizado).
- Correção do catálogo local: **GSE90977 é *Mus musculus*** (16 amostras, modelo animal) e não entra como sCJD humana. Registrado como candidato em [`IMPACTO.md`](IMPACTO.md).

## Limites

- Os metadados do GEO citados neste PR (espécie, contagens, réplica técnica) foram fornecidos pelo auditor e **não foram rebaixados nesta sessão**: os hosts do NCBI e do EBI não estão liberados na rede do ambiente. Onde houve uma segunda rota (resumo do artigo no PubMed), ela está anotada. `scripts/atualiza_catalogo.py --rede` refaz a consulta e grava `retrieved` e `sha256`.
- Rótulos de resultado: reprodução, extensão, hipótese, descritivo. Nada aqui é causalidade, mediação ou recomendação clínica.
