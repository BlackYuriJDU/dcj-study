# F0 — Existe GWAS de sCJD maior que o GCST90001389?

**Data da busca:** 15/12/2026 · **Plano:** [`../PLANO_RESULTADO_CIENTIFICO.md`](../PLANO_RESULTADO_CIENTIFICO.md) §3, F0 · **Rótulo:** `descritivo` (busca registrada, nenhum número novo de análise)

## Resposta curta

**Não.** Em 15/12/2026 não há GWAS caso-controle de sCJD com estatísticas públicas maior que o GCST90001389 (Jones et al. 2020; 4.110 casos, 13.569 controles). As análises de F1 e F2 continuam sobre ele.

A busca achou outra coisa: um **GWAS de duração clínica e de idade de início** da sCJD (Hummerich et al. 2024, *PLoS One*, [10.1371/journal.pone.0304528](https://doi.org/10.1371/journal.pone.0304528)). Ele tem estatísticas completas no GWAS Catalog (GCST90435377, duração, 3.773 casos; GCST90435378, início, 3.767 casos) e nunca foi usado neste repositório. Ele vira a frente F0b ([`../duracao_inicio/PLANO.md`](../duracao_inicio/PLANO.md)).

A busca também mostrou que a F2, como estava no plano (varredura genômica com eQTL e pQTL), **já foi feita** por Küçükali et al. 2025 e por Jiang et al. 2024. Ela não passa na porta de valor como descoberta e foi reformulada como **auditoria** dos genes que esses artigos priorizam ([`../auditoria_alvos/PLANO.md`](../auditoria_alvos/PLANO.md)).

## Busca 1 — GWAS Catalog (API REST v2)

`GET https://www.ebi.ac.uk/gwas/rest/api/v2/studies?efo_id=EFO_1000656` (EFO de "sporadic Creutzfeld Jacob disease", conferido no próprio GCST90001389). Resultado, 4 estudos:

| Estudo | PMID | Traço | Amostra | Estatísticas completas |
|---|---|---|---|---|
| GCST90001389 | 32949544 | sCJD (caso-controle) | 4.110 casos, 13.569 controles | sim (já usado no repo) |
| GCST90435377 | 39079175 | sCJD, duração clínica | 3.773 casos | **sim, não usado** |
| GCST90435378 | 39079175 | sCJD, idade de início | 3.767 casos | **sim, não usado** |
| GCST002878 | 25918841 | sCJD (caso-controle) | 434 casos, 1.939 controles | não |

Consultas por `MONDO_0005180` e `MONDO_0005108` devolvem estudos de Parkinson e de infecções virais, sem nenhum de doença priônica.

## Busca 2 — PubMed (E-utilities)

Termo: `(Creutzfeldt-Jakob[tiab] OR prion disease[tiab] OR prion diseases[tiab]) AND (genome-wide[tiab] OR GWAS[tiab] OR exome[tiab] OR whole-genome[tiab] OR genome sequencing[tiab]) AND 2023:2026[dp]`. Devolveu 24 registros. Os que importam:

| PMID | Artigo | O que é | Consequência aqui |
|---|---|---|---|
| 43040576 | GWAS chinês de sCJD (*Alzheimer's & Dementia* 2026) | 143 casos / 301 controles | Já está no repo (`relatorio_gwas_chines.md`, issue #14); pequeno demais para mudar o poder |
| 39079175 | Hummerich 2024, *PLoS One* | GWAS de duração e início | **F0b** |
| 39865733 | Küçükali 2025, *Brain* | TWAS/PWAS e coloc genômicos com eQTL de tecido e de tipo celular e pQTL cerebral; 32 genes priorizados | F2 vira **auditoria** |
| 38996988 | Jiang 2024, *Neurobiol Dis* | Multiômica com MR, coloc, eQTL de célula única, pQTL; 23 alvos, 5 com mais evidência (STX6, XYLT2, PDIA4, FUCA2, KIAA1614) | Entra na auditoria |
| 41004060 | Revisão (*Subcell Biochem* 2025) | "Human genetic evidence for new targets in prion diseases" | Contexto |
| 40824609 | MR microbiota × sCJD (*AMB Express* 2025) | MR com o mesmo GWAS | Fora de escopo |

Nenhum registro descreve GWAS caso-controle maior que o de Jones 2020.

## O que Hummerich 2024 já respondeu, e o que fica em aberto

Lido no texto completo (PMC11280162):

- O códon 129 (rs1799990) é o único determinante genômico da duração: p = 3,45×10⁻³⁶ no modelo aditivo, beta 0,34.
- Para a idade de início, nenhum SNP atingiu significância genômica. O gene HS6ST3 foi significativo num teste por gene.
- "No evidence that the sCJD genetic susceptibility genes, STX6 or GAL3ST1 … modify clinical phenotypes."
- Correlação genética entre duração e risco: 0,147, p = 0,79.

**O que fica em aberto:** "sem evidência" não é "sem efeito". O artigo não diz **qual efeito** dos alelos de risco de STX6 e GAL3ST1 sobre a duração e o início fica **excluído** pelo n de 3.770 casos. Essa é a pergunta da F0b.

Por que importa: se o alelo de risco de STX6 não muda a duração dentro de uma margem estreita, a genética sugere que STX6 age na **suscetibilidade** e não na **progressão**. Para STX6, isso aponta mais para prevenção do que para modificação do curso. É uma inferência genética, não farmacológica.

## GWAS chinês, depósito GVP000095

Continua como estava na issue #14: o acesso ao conteúdo não foi conferido. Com 143 casos, ele não muda nenhuma conclusão de poder.
