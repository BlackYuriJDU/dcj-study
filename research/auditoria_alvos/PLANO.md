# F2′ — Auditoria dos genes priorizados para sCJD por colocalização: plano fixado antes de calcular

**Data:** 15/12/2026 · **Estado:** plano escrito e commitado **antes** de qualquer colocalização ou cálculo sobre o GWAS nesta frente.

## Exposição prévia (declarada)

- Lidos: o texto completo de Küçükali et al. 2025 (*Brain* 148:3350–3363, PMC12404779) e as tabelas suplementares S1–S11 (arquivo `awaf032_supplementary_data.zip`, do bucket de acesso aberto do PMC). Os valores de PP.H4 e as faixas de p do GWAS por gene publicados nessas tabelas **foram vistos**.
- Lido: só o resumo de Jiang et al. 2024 (*Neurobiol Dis* 199:106599). Esse artigo não está no PMC.
- Nenhuma colocalização ou estatística do GWAS foi recalculada por este repositório para esses genes antes deste commit. As exceções são STX6 e KIAA1614, já analisados em `pipeline/reports/` e `research/onda2_stx6/`.

## Por que auditar em vez de descobrir

A varredura genômica (TWAS, PWAS e colocalização com eQTL e pQTL cerebrais) já foi feita duas vezes sobre o mesmo GWAS (ver [`../f0_gwas_maior/NOTA.md`](../f0_gwas_maior/NOTA.md)). Esses artigos propõem alvos de fármaco (Jiang 2024: XYLT2 "para reposicionamento", XYLT2 e PDIA4 "druggable"). Küçükali 2025 prioriza 32 genes em 30 loci, e 26 desses loci não são genômicos (rótulo "Other" na S4).

O método usado por Küçükali para chamar uma colocalização foi `coloc.abf` com priors padrão (p12 = 10⁻⁵) e **PP.H4 ≥ 0,70**, gene a gene, em 24 catálogos de eQTL e 1 de pQTL. Com um eQTL forte, o PP.H4 do `coloc.abf` sobe acima de 0,7 sempre que a variante do eQTL tem uma associação **nominal** no GWAS. A pergunta é se a evidência do GWAS por trás desses genes é distinguível do que uma janela qualquer do genoma oferece.

## Porta de valor

| Campo | Resposta |
|---|---|
| Pergunta | Os genes priorizados por colocalização fora dos 3 loci genômicos têm evidência no GWAS acima do fundo do genoma, e as colocalizações resistem a um prior mais estrito? |
| O que cada resposta muda | Se não: os alvos propostos (PDIA4, XYLT2, MANF, FUCA2, LGR6 etc.) não têm suporte genético distinguível do acaso, e quem prioriza alvos para sCJD deveria saber disso. Se sim: confirmação independente de pelo menos parte da lista |
| Efeito plausível × MDE | Não se aplica: é auditoria de evidência publicada, não detecção de efeito. O que limita é o acesso aos catálogos (abaixo) |
| Novidade | Não há auditoria publicada desses alvos (busca em [`../f0_gwas_maior/NOTA.md`](../f0_gwas_maior/NOTA.md)) |
| Destino | P (passa pelo pacote completo se entrar em manuscrito) |
| Limite de rodadas | 2 |

## Dados

- **GWAS:** GCST90001389. Arquivo GRCh37 do repositório, com MD5 conferido, e arquivo **harmonizado do GWAS Catalog em GRCh38** (`32949544-GCST90001389-EFO_1000656.h.tsv.gz`), com MD5 conferido contra o `md5sum.txt` do diretório. Usa-se o harmonizado para casar com o eQTL Catalogue (GRCh38) sem liftover próprio. Antes de usar, confere-se que beta, EP e p são idênticos aos do arquivo GRCh37 nas variantes casadas.
- **eQTL acessíveis** (eQTL Catalogue r8, estatísticas completas por tabix): GTEx cortex QTD000171, frontal cortex QTD000176, hippocampus QTD000181 e anterior cingulate cortex (BA24) QTD000151. São os quatro conjuntos GTEx de Küçükali (S2). O eQTL Catalogue os rotula `GTEx_v10`, mas os arquivos servidos são os do GTEx v8 (`relatorio_conferencia_n_qtl_gwas.md`), que é a versão que Küçükali declara. O ROSMAP QTD000434 do eQTL Catalogue entra só como **replicação com outro processamento**, nunca como reprodução do "ROSMAP DLPFC" de Küçükali, que vem da reanálise de Bellenguez 2022.
- **Não acessíveis** a partir daqui: Mayo, MSBB (AMP-AD, Synapse), Bryois 2022 e MiGA (Zenodo, bloqueado para este IP em 15/12) e o pQTL do ROSMAP (Wingo, Synapse). Os genes cuja evidência vem só desses conjuntos são avaliados apenas pelo lado do GWAS (A2, A3), que não precisa do QTL.

## Unidade e genes avaliados

A unidade é o gene. Avaliam-se todos os genes com Tier 1 ou Tier 2 na S4 de Küçükali 2025 (32 genes) e, em separado, os 5 de Jiang 2024 com mais evidência (STX6, XYLT2, PDIA4, FUCA2, KIAA1614). Controles: STX6 (positivo) e os genes do locus GAL3ST1 e PRNP (loci genômicos).

## Análises e regras (fixadas aqui)

| # | Pergunta | Análise | Regra |
|---|---|---|---|
| A1 | As colocalizações publicadas se reproduzem? | Para cada linha das S5 em GTEx cortex, frontal cortex, hippocampus e BA24: `coloc.abf` (`pipeline/lib/coloc_abf.py`) com priors padrão, todas as variantes casadas na janela cis do eQTL Catalogue (±1 Mb do TSS) | **Reproduz** se \|ΔPP.H4\| ≤ 0,05 **e** o mesmo lado de 0,70. Senão, "não reproduz", e a causa é investigada antes de qualquer outra leitura |
| A2 | A evidência do GWAS no locus está acima do fundo? | Para cada gene: menor p do GWAS em [início − 1 Mb, fim + 1 Mb] (GRCh38), a mesma janela de Küçükali. Comparada com a distribuição do menor p em **janelas aleatórias do mesmo comprimento** pelos autossomos (10.000 janelas; semente fixa; excluídas as que tocam ±1 Mb dos 3 loci genômicos) | **Percentil genômico** = fração das janelas aleatórias com menor p ≤ o do gene. O locus está "acima do fundo" se o percentil for < 5% |
| A3 | Que p do GWAS basta para PP.H4 ≥ 0,70? | Analítico, com o próprio `coloc_abf`: para um eQTL dominante (uma variante com fator de Bayes muito maior que as demais), o \|z\| mínimo do GWAS nessa variante que leva a PP.H4 ≥ 0,70 com p12 = 10⁻⁵, 5×10⁻⁶ e 10⁻⁶. Usa EP típico do GWAS (mediana na janela) | Reportado como limiar de p. Compara-se com a fração de variantes do genoma com p abaixo dele |
| A4 | O resultado resiste a um prior mais estrito? | A1 com p12 = 5×10⁻⁶ e 10⁻⁶ (os mesmos valores usados para STX6 no repositório) | **Robusto** se PP.H4 ≥ 0,70 com p12 = 5×10⁻⁶; **frágil** se só passa com 10⁻⁵ |
| A5 | Replica em outro processamento? | A1 no ROSMAP QTD000434 para os genes das S5 | Descritivo |
| A6 | Controles | STX6 tem de dar PP.H4 ≥ 0,9 nos 4 conjuntos GTEx; KIAA1614 é comparado com o que o repo já tem (`relatorio_coloc_kiaa1614.md`: GTEx DLPFC sozinho 0,81) | Se STX6 falhar, há erro de pipeline e nada é reportado antes de achá-lo |

**Leitura final, por gene:** o desfecho primário é a tabela gene × {A1 reproduz, A2 percentil, A4 robusto}. A frase do relatório conta quantos dos genes priorizados **fora dos 3 loci genômicos** têm percentil < 5% em A2 **e** colocalização robusta em A4, quando A4 é avaliável. Não há teste de hipótese sobre essa contagem: é descrição de evidência.

## O que este plano NÃO pode concluir

- Que um gene **não** participa da sCJD. Evidência fraca no GWAS não é evidência de ausência.
- Nada sobre os conjuntos a que não temos acesso, além do lado do GWAS.
- O percentil de A2 usa o próprio GWAS, que contém sinal poligênico verdadeiro (h²SNP 0,18–0,26, Hummerich 2024). Ele não é um nulo puro: ele mede se o locus se destaca do genoma, não se o locus é nulo.
- Colocalização não é mediação. Nada de causalidade nem de clínica.
- Qualquer análise não listada aqui entra no relatório marcada como **pós-plano**.
