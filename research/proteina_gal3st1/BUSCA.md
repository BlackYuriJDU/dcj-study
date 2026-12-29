# Arte prévia: a camada de proteína dos loci de risco da sCJD

Buscas feitas em 29/12/2026, antes de congelar o pré-registro. Cada linha diz o que foi procurado,
onde, e o que foi **lido**. Não achar não é prova de não existir.

## 1. Existe GWAS público da proteína GAL3ST1?

| Onde | Consulta | Resultado |
|---|---|---|
| GWAS Catalog, lista completa de estudos (`gwas-catalog-download-studies-v1.0.3.1.tsv` e a de não publicados, release baixada em 29/12/2026) | `GAL3ST1`, `galactosylceramide sulfotransferase` no campo do traço | 5 estudos: GCST90427447 (líquor, Western 2024), GCST90090264 (soro, Gudjonsson 2022), GCST90238999 (plasma afro-americano, Surapaneni 2022), GCST90444010 (soro Shetland, Kuliesius 2025) e GCST90247681 (Pietzner 2021, Fenland, sem sumário completo **no catálogo**; ele está no Synapse, ver seção 4) |
| API v2 do GWAS Catalog | `studies/GCST90090264` | 5.353 islandeses, GRCh37, CC0, sumário completo |
| FTP do EBI | pastas dos quatro acessos | arquivos presentes, com md5 publicado; três têm versão harmonizada com índice |

Conclusão, corrigida em 29/12/2026 depois da segunda revisão: as quatro medidas com sumário completo **no
GWAS Catalog** são de aptâmero (SomaScan). A versão anterior tratava as quatro como todas as que existem, e
não são: ver a seção 4. Não achei GWAS dessa proteína por Olink nem por espectrometria de massa.

## 2. Alguém já testou essa camada contra o risco de sCJD?

| Onde | Consulta | O que foi lido |
|---|---|---|
| PubMed | `GAL3ST1 AND Creutzfeldt-Jakob` | 3 artigos (PMID 39865733, 32949544, 32565065), os três já citados no projeto |
| PubMed | `Creutzfeldt-Jakob AND (proteome-wide OR pQTL OR "protein quantitative trait") AND (Mendelian OR colocalization)` | 2 artigos: Küçükali 2025 (39865733) e Jiang 2024 (38996988) |
| Europe PMC, texto completo | `"GAL3ST1" AND (pQTL OR "protein quantitative trait")`; `"GAL3ST1" AND (prion OR "Creutzfeldt-Jakob") AND (pQTL OR proteome OR "cerebrospinal fluid")`; `"trans-pQTL" AND "Creutzfeldt-Jakob"`; `("rs2267161" OR "rs2267158")` | 6, 18, 3 e 9 resultados. Nenhum testa proteína de GAL3ST1 contra risco de sCJD |
| OpenAlex | 6 formulações sobre GAL3ST1 e proteína, sulfatídeo e príon, pQTL e líquor na sCJD | 22 trabalhos, nenhum novo além dos acima |
| Depósito de Küçükali 2025 (Zenodo 10.5281/zenodo.12507355), já versionado em `../comparacao_kucukali_2025/dados/deposito_loci.tsv` | linhas de `pQTL` | só STX6 (ROSMAP DLPFC, PP.H4 0,9917) e PRNP (0,4107). **Nenhuma linha de proteína de GAL3ST1** |
| Ruhan 2026, GWAS de sCJD em população chinesa (PMID 43040576, texto completo lido em PMC) | seção de métodos e tabelas de QTL | usa pQTL de cérebro (Wingo, Banner, ROSMAP) e de soro (Westlake); nenhum pQTL de GAL3ST1; e nessa coorte o líder europeu do GAL3ST1 dá p = 0,58 |

**Conclusão.** A camada de proteína do GAL3ST1 contra o risco de sCJD não aparece testada em nenhuma
das fontes lidas. Para STX6 e PRNP existe colocalização publicada com pQTL de **cérebro**, que é o
que torna esses dois loci úteis como calibração aqui; em **fluido** (líquor e soro) não achei nenhuma.

## 3. Achados de contexto que entraram na leitura

- Harshfield 2021 (PMID 34503513, PROMIS, 5.662 paquistaneses, lipidômica com sumário completo no
  GWAS Catalog): `rs2267161` aparece associada a um traço anotado como `PG(32:1)+OAc`, m/z 779,5078.
  O sulfatídeo d18:1/16:0 tem [M−H]⁻ em 778,5145, cujo isótopo M+1 cai em 779,5178, a 13 ppm do
  valor anotado. Fica como pergunta aberta, **fora deste pré-registro**: se a anotação for do
  isótopo do sulfatídeo, haveria um teste do mesmo sinal fora da Europa. Não foi investigado aqui.
- Maass 2026 (Acta Neuropathol Commun, doi:10.1186/s40478-026-02247-5): proteínas de mielina e de
  oligodendrócito alteradas no líquor da sCJD. Sem sumário genético, então não entra como dado.
- Hill 2025 (Acta Neuropathol, doi:10.1007/s00401-025-02946-8): sintaxina-6 modifica fenótipos
  priônicos in vivo. Contexto do porquê de STX6 servir de calibração.

## 4. Fora do GWAS Catalog (acrescentado em 29/12/2026, depois dos resultados)

A primeira busca olhou só o GWAS Catalog. A segunda revisão apontou o deCODE; os outros dois achei ao
conferir. Nenhum resultado desses estudos nas janelas dos loci foi lido, fora a tabela do deCODE.

| Estudo | O que tem | Acesso | O que foi lido |
|---|---|---|---|
| deCODE, Ferkingstad 2021 (PMID 34857953) | 35.559 islandeses, SomaScan; GAL3ST1 8696_15, STX6 10945_11, PRNP 6545_58 | sumário completo por formulário em decode.com/summarydata, **não pedido** | Tabela Suplementar 2: 28.191 associações com p ≤ 1,8×10⁻⁹; 21 desses três aptâmeros, todas em trans |
| Fenland, Pietzner 2021 (PMID 34648354) | 10.708 europeus, SomaScan, os mesmos três aptâmeros | Synapse, pasta syn51824537: `G3ST1_8696_15.txt.gz` (syn53002885), `Syntaxin_6_10945_11.txt.gz` (syn53018665), `PRIO_6545_58.txt.gz` (syn53012598). Exige aceitar os termos | só os nomes dos arquivos |
| UK Biobank PPP, Sun 2023 (PMID 37794186) | plasma por **Olink**: tem STX6, não tem GAL3ST1 nem PRNP (lista de proteínas do UK Biobank, codificação 143) | Synapse, `STX6_O43752_OID21219_v1_Oncology.tar` (syn51471422), europeus, n = 32.907 segundo o Open Targets | só o nome do arquivo e o n |

Uma consulta minha ao Open Targets pela variante rs11586493 voltou sem pQTL. Ela **não vale como
evidência**: testada com rs704, um pQTL conhecido de centenas de proteínas, devolveu um único registro.
