# Busca — queries congeladas

Congeladas em 2026-12-15 (PR 0). Mudar uma query exige PR de consolidação com a query antiga, a nova e o motivo. `scripts/atualiza_catalogo.py --rede` roda exatamente estas queries e grava o retorno bruto com data e sha256; **nesta sessão elas não foram executadas** (hosts do NCBI e do EBI não liberados na rede do ambiente). A cobertura do PR 0 é, portanto, o catálogo local mais as correções fornecidas pelo auditor.

## Queries

| ID | Repositório | Endpoint | Query |
|---|---|---|---|
| Q-GEO-1 | GEO (E-utilities, `db=gds`) | `esearch.fcgi` | `("Creutzfeldt-Jakob Syndrome"[MeSH] OR Creutzfeldt[All Fields] OR prion[All Fields]) AND "Homo sapiens"[Organism] AND gse[Entry Type]` |
| Q-GEO-2 | GEO (E-utilities, `db=gds`) | `esearch.fcgi` | `(Creutzfeldt[All Fields] OR prion[All Fields]) AND gse[Entry Type]` (todas as espécies, para registrar o que foi excluído por espécie) |
| Q-ENA-1 | ENA Portal API | `/ena/portal/api/search?result=study` | `study_title="*Creutzfeldt*" OR study_title="*prion*"` |
| Q-ENA-2 | ENA Portal API | `/ena/portal/api/search?result=read_run` | `tax_eq(9606) AND (study_title="*Creutzfeldt*" OR study_title="*prion*")` |
| Q-GWAS-1 | GWAS Catalog REST | `/gwas/rest/api/efoTraits/search/findByEfoTrait` | trait `Creutzfeldt Jakob disease` (e `sporadic Creutzfeldt Jakob disease`) |
| Q-GWAS-2 | GWAS Catalog summary statistics | `/gwas/summary-statistics/api/` | estudos com sumstats para os traits de Q-GWAS-1 |
| Q-PRIDE-1 | PRIDE Archive API v2 | `/pride/ws/archive/v2/search/projects` | `keyword=Creutzfeldt` e `keyword=prion`, `organisms=Homo sapiens (human)` |

## Critérios de inclusão

1. Espécie *Homo sapiens*.
2. Inclui sCJD (não só príon genético, adquirido ou modelo).
3. Dados por amostra ou sumstats públicos, sem DUA.

## O que ficou fora (por desenho)

| Fonte | Motivo |
|---|---|
| dbGaP, EGA | Acesso controlado (DUA); o catálogo local registra que não há estudo priônico humano no dbGaP |
| ArrayExpress/BioStudies isolado | Coberto em parte via ENA; busca própria fica para PR de consolidação |
| Synapse, EBRAINS, OpenNeuro, Kaggle, UK Data Service | Verificados negativos no catálogo local; não reconsultados |
| Literatura (PubMed) | Não é repositório de dados; usado só como segunda rota de metadados |
| Modelos animais e culturas | Fora do escopo de sCJD humana (registrados em `TRIAGEM.md` quando aparecem) |
| Príon genético (gCJD, FFI, GSS) | Comparadores genéticos, fora do escopo; registrados em `TRIAGEM.md` |
| Vigilância agregada | Classe B descritiva; sem inferência por amostra |
