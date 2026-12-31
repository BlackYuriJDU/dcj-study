# Portão de arte prévia do programa

*Rodado em 2026-12-31, antes de qualquer plano congelado e antes de qualquer dado de análise ser
lido. Exigido por [`PROGRAMA.md`](PROGRAMA.md) §2 e §5.*

Este arquivo registra **o que foi buscado, em que índice, e o que foi lido em texto completo** —
não um resumo do que se lembra. A regra que o criou está em `ultrathinkb` e vem de uma falha real:
uma sessão declarou que não existia estimativa publicada de uma quantidade central enquanto o texto
principal de um artigo citado a reportava.

## 1. O que foi buscado e onde

| Pergunta | Índice | Consulta | Data |
|---|---|---|---|
| Alguém já relacionou STX6 ou GAL3ST1 com duração ou idade de início da sCJD? | Europe PMC (`/search`) | `AUTH:"Hummerich" AND (sporadic Creutzfeldt-Jakob) AND (duration OR onset)` | 2026-12-31 |
| Quem são os autores e qual a citação exata de cada artigo acima? | metadados do editor (`citation_*`) e XML do PLOS | leitura direta | 2026-12-31 |
| Mammana 2025 reporta a sintaxina-6? | texto completo no site do editor (BMC) | busca literal por `STX6`, `Syntaxin`, `syntaxin` | 2026-12-31 |
| A sintaxina-6 está mesmo no painel Olink usado? | Europe PMC | `"STX6" AND "Cell Regulation" AND Olink` | 2026-12-31 |
| A tabela 1 de Hill 2025 está transcrita certa, e o que mais ela traz? | site do editor, endpoint da tabela | `.../10.1007/s00401-025-02946-8/tables/1` | 2026-12-31 |

Lidos em texto completo: Hummerich 2024 (PLOS ONE, manuscrito XML), Hill 2025 (Acta Neuropathol,
página do editor e tabela 1), Mammana 2025 (Acta Neuropathol Commun, página do editor e o anexo 2,
que é índice de métodos e figuras). **Não lido:** os anexos `.xlsx` de Mammana 2025 (anexos 3, 4 e 7),
que são as tabelas de resultado — a Camada A depende de não os abrir antes do plano.

"Não encontrei" não é "não existe": as consultas acima são as que foram feitas, nas datas acima.

## 2. Os cinco achados

### 2.1 A predição central da Subida 1 já está publicada, como negativo narrativo

Hummerich H, Speedy H, Campbell T, Darwent L, Hill E, Collins S, et al. (44 autores) *Genome wide
association study of clinical duration and age at onset of sporadic CJD.* PLOS ONE 2024;19:e0304528,
[doi:10.1371/journal.pone.0304528](https://doi.org/10.1371/journal.pone.0304528). Resultados:

> "Interestingly, there was no evidence that the sCJD genetic susceptibility genes, STX6 or GAL3ST1,
> which were identified in the previously published case-control study, modify clinical phenotypes."

Discussão:

> "The only locus common to both GWAS studies is PRNP, with no evidence that SNPs at the STX6 or
> GAL3ST1 loci have any effect on clinical phenotypes in lead SNP association, gene-based or pathway
> analyses."

**Consequência para o programa.** A frase "os nossos loci nunca foram olhados neles" é verdadeira
sobre este repositório e enganosa sobre a literatura. O que está publicado, porém, é um negativo
**sem estimativa, sem intervalo, sem efeito mínimo detectável e sem teste de equivalência**. O braço
passa a ser *medir o limite*, não *achar o buraco*. Corrigido em `PROGRAMA.md` no mesmo PR; a
afirmação anterior está em [`CORRECOES.md`](../../CORRECOES.md).

### 2.2 A pendência da dose letal de Hill 2025 é ambiguidade do próprio artigo

Hill E, Patel MM, Ribes JM, et al. Acta Neuropathol 2025;150(1):48,
[doi:10.1007/s00401-025-02946-8](https://doi.org/10.1007/s00401-025-02946-8). Resultados:

> "which was reduced in Stx6−/− mice by a log order of magnitude relative to Stx6+/+ mice (10^5.82
> LD50/mL and 10^6.61 LD50/mL, respectively) by the Spearman–Karber method or ~0.5 log difference
> with the Reed and Muench method"

O "respectively" pareia 5,82 com Stx6+/+. A oração anterior, ao dizer que a dose efetiva **caiu** no
Stx6−/−, exige o contrário. As duas leituras não cabem na mesma frase. A leitura coerente com a
direção da taxa de ataque (o Stx6+/+ adoece mais) é **5,82 no Stx6−/− e 6,61 no Stx6+/+**. Fica
declarada como leitura, não como dado do artigo. Métodos: Spearman-Kärber dá 0,79 log10; Reed e
Muench, cerca de 0,5.

### 2.3 A tabela 1 confere, e traz mais do que o programa usava

Conferida na tabela publicada (não no corpo do texto): por diluição, 13/15 contra 11/14; 10/13 contra
7/13; 3/12 contra 1/14; 1/11 contra 0/15. Combinada 27/51 (52,9%) contra 19/56 (33,9%), **OR 2,19
(1,01–4,56)** e **P(genótipo) = 0,0500**, este último descrito nos métodos como vindo de "binary
logistic regression analysis with genotype and dose as factors". Os intervalos por diluição também
estão na tabela e agora estão no TSV. O que se conclui disso está em `PROGRAMA.md` §2, Camada C, e
sai de [`scripts/poder.py`](scripts/poder.py).

### 2.4 O lado animal da predição da Subida 1 está publicado, com número

Mesmo artigo:

> "incubation times (Stx6−/− median [95% confidence interval] = 139 days [134–141] vs. Stx6+/+ =
> 140.5 days [139–144])"

com ausência de diferença em cinética de propagação, PrPSc, NfL sérico, neurotoxicidade e regulação
compensatória de outras sintaxinas. Ou seja: **o camundongo diz "age na instalação, não no curso" com
estimativa; o humano diz o mesmo sem estimativa nenhuma.**

### 2.5 A Camada A continua cega, e a cegueira foi conferida sem abrir a tabela

Bentivenga GM, Mammana A, Gogishvili D, Baiardi S, Vittoriosi E, Mastrangelo A, et al. *Distinct
cerebrospinal fluid proteomic signatures define clinicopathological subtypes of sporadic
Creutzfeldt-Jakob disease and predict patient survival.* Acta Neuropathol Commun 2026;14:14 (online em
15/12/2025), [doi:10.1186/s40478-025-02168-9](https://doi.org/10.1186/s40478-025-02168-9). Os três
primeiros autores contribuíram igualmente, e é por isso que o programa o chama de "Mammana 2025";
a citação convencional é Bentivenga 2026. Busca literal no texto
completo por `STX6`, `Syntaxin` e `syntaxin`: **nenhuma ocorrência**. Logo o artigo não reporta a proteína e o braço é extensão, não reprodução.

A presença no painel foi confirmada por **fonte independente, que não mede sCJD**: Mravinacová S,
et al. *Analysis of Cerebrospinal Fluid Extracellular Vesicles by Proximity Extension Assay.* Int J
Mol Sci 2020;21:9425, [doi:10.3390/ijms21249425](https://doi.org/10.3390/ijms21249425), que descreve
o painel assim:

> "the 'cell regulation' panel, which included C-JUN ..., ARYLSULFATASE B, and STX6 and STX16"

Desenho de Mammana 2025, copiado da fonte e não da memória: PEA, nove painéis Target 96
(Cardiovascular II, Cell Regulation, Immune Response, Inflammation, Metabolism, Neuro Exploratory,
Neurology, Oncology II, Organ Damage), 828 ensaios com 27 proteínas repetidas em mais de um painel,
**797 distintas por amostra**; 42 MM(V)1, 42 VV2, 42 MV2K e 42 controles; normalização por
amostras-ponte com `OlinkAnalyze` 4.2.0; **imputação KNN (k = 3)**; **só uma réplica mantida** quando
a proteína aparece em mais de um painel.

Dois efeitos no plano da Camada A, a declarar antes de abrir o dado: o valor da sintaxina-6 depende de
qual réplica de painel ficou e do tratamento de valores abaixo do limite de detecção; e **NPX é log2**,
de modo que a conversão para desvio-padrão é um passo explícito, com a fórmula escrita no plano.

## 3. Estado de cegueira e exposição prévia, por braço

| Braço | Cegueira | Exposição prévia declarada |
|---|---|---|
| Camada A — sintaxina-6 no líquor | **cego** | Desenho, tamanhos de grupo, nome dos painéis e a presença da proteína no painel (por fonte independente). Nenhum valor de sintaxina-6, em nenhuma comparação. Nenhum anexo `.xlsx` aberto. |
| Camada B — pQTL maior | cego | Só identificadores e tamanhos de amostra. |
| Camada C — camundongo | **não cego** | A tabela 1 inteira, os intervalos por diluição, o P publicado e os tempos de incubação. Tudo o que esta camada faz sobre ela é reprodução ou nota técnica. |
| Subida 1 — dossiê | **parcial** | O negativo narrativo de §2.1 e o lado animal de §2.4 foram lidos. Os arquivos GCST90435377 e GCST90435378 **não** foram abertos nos nossos loci. |
| Subida 2 — sulfatídeo | cego | — |
| Subida 3 — atlas | cego | — |

## 4. O que fica por conferir

- O método do intervalo de confiança publicado em Hill 2025 (1,01–4,56) não é declarado no artigo e
  não se reproduz por Wald, perfil de verossimilhança nem exato condicional na tabela bruta
  (`scripts/poder.py`). Fica registrado como não reproduzido, não como erro.
- A S6 Table de Hummerich 2024, onde a correlação genética aparece como 0,1467 com "95% CI 0.92,1.21"
  — um intervalo que não contém o próprio ponto. Conferir antes de qualquer uso; é entrada da
  Subida 1, não um achado deste arquivo.
- O artigo de Mammana 2025 também faz análise de sobrevida por subtipo ("predict patient survival" no
  título). Isso é entrada do piloto do atlas (Subida 3), e não muda a Camada A: a busca literal por
  `STX6` continua sem nenhuma ocorrência, inclusive na parte de sobrevida.
- Se os anexos de Mammana 2025 trouxerem só proteínas filtradas por FDR, e não as 797, a Camada A
  perde o dado. Isso se confere pelo cabeçalho, sem ler a linha da sintaxina-6, e é o primeiro passo
  do plano dela.
