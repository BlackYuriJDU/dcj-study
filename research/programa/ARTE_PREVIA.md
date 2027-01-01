# Portão de arte prévia do programa

*A primeira passada (§§1 a 4) foi rodada em 2026-12-31, antes de qualquer plano congelado e antes de os
anexos da Camada A serem abertos. A segunda (§5), do mesmo dia, foi registrada depois de eles serem abertos e
de 12 células de desfecho terem sido vistas por acidente (`CORRECOES.md`, erros 54 e 96). Exigido por
[`PROGRAMA.md`](PROGRAMA.md) §2 e §5.*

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
que é índice de métodos e figuras). Os anexos `.xlsx` de Mammana 2025 (3, 4 e 7), que são as
tabelas de resultado, não tinham sido abertos quando este parágrafo foi escrito. Foram abertos logo depois, em
31/12/2026, para o INV de §5.1; o que se viu neles está na tabela de exposição, mais abaixo. *(Corrigido em
01/01/2027: aqui ainda dizia "Não lido"; `CORRECOES.md`, erro 96.)*

"Não encontrei" não é "não existe": as consultas acima são as que foram feitas, nas datas acima.

## 2. Os cinco achados da primeira passada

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
Stx6−/−, exigiria o contrário. **Mas o antecedente mais próximo do "respectively" é justamente
*"reduced in Stx6−/− … relative to Stx6+/+"*, e por ele há uma leitura consistente**: pelo uso normal
do inglês a frase é ambígua, não autocontraditória, e a acusação mais forte fica retirada. A leitura coerente com a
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

### 2.5 O artigo da Camada A não reporta a sintaxina-6, e isso foi conferido sem abrir a tabela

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
**797 distintas por amostra**, na conta do artigo (são 797 ensaios e 796 proteínas: a NPPB tem dois, §5.1); 42 MM(V)1, 42 VV2, 42 MV2K e 42 controles; normalização por
amostras-ponte com `OlinkAnalyze` 4.2.0; **imputação KNN (k = 3)**; **só uma réplica mantida** quando
a proteína aparece em mais de um painel.

Dois efeitos no plano da Camada A, a declarar antes de abrir o dado: o valor da sintaxina-6 depende de
qual réplica de painel ficou e do tratamento de valores abaixo do limite de detecção; e **NPX é log2**,
de modo que a conversão para desvio-padrão é um passo explícito, com a fórmula escrita no plano.

## 3. Estado de cegueira e exposição prévia, por braço

| Braço | Cegueira | Exposição prévia declarada |
|---|---|---|
| Camada A — sintaxina-6 no líquor | **parcial, com exposição declarada** | Desenho, tamanhos de grupo, nome dos painéis e, depois do INV de §5.1, a estrutura dos três anexos: cabeçalho, número de linhas por comparação, rodapé e a linha de metadado de plataforma da sintaxina-6 no anexo 3 (`STX6 · Syntaxin-6 · O43752 · STX6 · Cell Regulation`), que não contém desfecho. **Nenhum valor de sintaxina-6 deste artigo foi lido.** Mas 12 células de log2FC, beta, P e Q de **três outras proteínas** (4E-BP1, 5'-NT e AARSD1, em `CJD vs CTRL`) foram impressas por acidente em 31/12/2026, e esta linha dizia o contrário até 01/01/2027 (`CORRECOES.md`, erro 54; `../liquor_stx6/PRE_REGISTRO.md` §2). **E, lida de propósito, a identificação das 80 proteínas do MOESM7** (*“of most promising biomarker candidates”*): a sintaxina-6 **não está** nessa lista, o que é informação derivada dos resultados e enviesa contra a direção prevista (erro 91). **Exposição prévia que precisa ser dita:** o repositório já tem sintaxina-6 em líquor por outra rota e com direção conhecida — pQTL de Western 2024, +0,1214 DP por alelo de risco (IC +0,0759 a +0,1668), PP.H4 0,9795 (`../proteina_gal3st1/`), e `../proteina_gal3st1/EMENDAS.md` já registra que "o painel já não era cego pelo líquor de STX6". São doadores **sem** príon e efeito de **genótipo**, não de doença, mas a direção prevista desta camada ("mais em doentes") é a mesma daquele +0,121, e quem avalia o pré-registro tem de saber disso. |
| Camada B — pQTL maior | cego | Só identificadores e tamanhos de amostra. |
| Camada C — camundongo | **não cego** | A tabela 1 inteira, os intervalos por diluição, o P publicado e os tempos de incubação. Tudo o que esta camada faz sobre ela é reprodução ou nota técnica. |
| Subida 1 — dossiê | **parcial** | O negativo narrativo de §2.1, o lado animal de §2.4 e os três achados de §5 foram lidos. Os arquivos GCST90435377 e GCST90435378 **não** foram abertos nos nossos loci. |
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
- ~~Se os anexos de Mammana 2025 trouxerem só proteínas filtradas por FDR, a Camada A perde o
  dado.~~ **Conferido em §5.1: trazem as 797.**

## 5. Segunda passada do portão (31/12/2026)

A primeira passada usou as redações do próprio programa. Esta usou outras, e em outro índice
(Europe PMC, consultas `(STX6 OR "syntaxin-6") AND (CSF OR "cerebrospinal fluid")`,
`("syntaxin-6" OR STX6) AND (Creutzfeldt OR "prion disease")`, mais Crossref para conferir autoria).
Achou quatro coisas que mudam o programa. **A regra de "não achei não é não existe" vale aqui também:
esta seção diz o que foi aberto, não o que o campo tem.**

### 5.1 INV da Camada A: os anexos trazem os 797 ensaios, e o braço vive

Baixados os três anexos `.xlsx` de Mammana 2025 para ler **só a estrutura**
(`scripts/` do braço, em `../../research/liquor_stx6/`). Não foi só ela: o primeiro rascunho do script
imprimiu também 12 células de desfecho de três proteínas, nenhuma delas a sintaxina-6 nem controle
(`CORRECOES.md`, erro 54).

| Anexo | Título publicado | Forma |
|---|---|---|
| 3 | *Supplementary Table 1. List of proteins measured in each sample* | 797 IDs distintos, com UniProt, gene e painel; **sem nenhum valor** |
| 4 | *Supplementary Table 3. Differential expression analysis results* | **797 × 7 comparações = 5.579 linhas**, com log2FC (NPX), beta, P e Q |
| 7 | *Supplementary Table 6. Biological...* | 80 proteínas anotadas; a sintaxina-6 **não** está entre elas |

Os dois conjuntos de 797 identificadores são idênticos (nenhum sobra de um lado nem do outro).
As sete comparações são `CJD vs CTRL`, `MM(V)1 vs CTRL`, `VV2 vs CTRL`, `MV2K vs CTRL`,
`VV2 vs MM(V)1`, `MV2K vs MM(V)1` e `MV2K vs VV2`, com 797 linhas cada. **Nada é filtrado por FDR**:
o risco que mataria a Camada A não se realizou. O rodapé declara o modelo, literalmente:

> *a Beta coefficients from the linear model including age, sex, and diagnostic group as covariates are shown*

Ou seja: a tabela traz o efeito **bruto** (log2FC) e o **ajustado** por idade e sexo, lado a lado.
Três consequências para o plano, todas registradas antes de ler qualquer valor da sintaxina-6: (i) o desfecho
primário usa o beta ajustado, não o log2FC; (ii) a sintaxina-6 está em **um** painel só
(*Cell Regulation*), então o caveat da réplica de painel **não se aplica a ela** — a única proteína
com dois ensaios no painel inteiro é a NPPB; (iii) há, no mesmo arquivo e no mesmo painel, a
**sintaxina-16** (`STX16 · O14662`), que é da mesma família SNARE e não tem sinal de GWAS na sCJD:
vira controle de especificidade pré-declarado. Nenhum valor da sintaxina-16 foi lido.

### 5.2 Há um segundo camundongo, e ele diz o contrário sobre o curso

**Hill E, Linehan J, Farmer M, Jakubcova T, Hamdan S, Tomlinson A, Purro S, Argentina F, Jones E,
Kaye N, Fitzhugh C, de Silva R, Brandner S, Collinge J, Cunningham TJ, Mead S.** *Modification of
early behavioural, physiological and neuropathological endpoints by syntaxin-6 knockout in a
humanised P301S transgenic model of tauopathy.* **Acta Neuropathol 2026;151:44**
([doi:10.1007/s00401-026-03009-2](https://doi.org/10.1007/s00401-026-03009-2), PMC13102793,
aberto; texto completo lido pela página do editor). Mesmo grupo do experimento em príon.

O artigo repete, com as palavras dos autores, a leitura que §2.4 montou para o príon:

> *mice with knockout of murine syntaxin-6 showed reduced risk of developing disease after a low dose
> prion inoculation suggesting syntaxin-6 influences early stages of prion disease in line with the
> human genetic studies. **Conversely, syntaxin-6 did not affect prion propagation kinetics or
> toxicity during established disease.***

E acrescenta o que o programa não tinha: num modelo de **tauopatia**, a mesma deleção **muda** o
curso — resgate parcial do déficit motor dos meses 1 a 4, proteção da marcha aos 5,5 meses, efeito
sobre peso e fragilidade, menos neurodegeneração no córtex superficial aos 3 meses e mais cobertura
sináptica aos 5, com *aumento* localizado de patologia tau no mesmo animal. Os autores resumem como
*"modulating predominantly early stages of the disease"*.

> **Efeito no programa:** a frase "o camundongo diz que age na instalação, não no curso" continua
> verdadeira **em príon**, e passa a ser uma frase com escopo: em tau, a mesma perda muda desfecho de
> curso. A Subida 1 ganha uma coluna, não perde a pergunta: o que falta continua sendo o lado
> **humano** da duração, com estimativa.

Nota de citação: a lista de referências desse artigo atribui o DOI `10.1093/brain/awaf032` a
"Hill E, Watzeels T, Hummerich H, …". O Crossref desse DOI dá **Küçükali F, Hill E, Watzeels T,
Hummerich H, Campbell T, Darwent L e col. (43 autores), Brain 2025;148:3350–3363**. Quem está certo é
este repositório, que já o cita como Küçükali 2025. Fica registrado porque a conferência foi feita.

### 5.3 Há um GWAS novo de sCJD, e ele "não replica" os nossos dois loci

**A R, Liang DL, Cao RD, Gao LP, Zhou W, Xiao K, Xu B, Xu R, Zhang WW, Shi Q, Chen C, Dong XP.**
*Genome-wide association and multi-omics analysis of sporadic Creutzfeldt-Jakob disease in a Chinese
population.* **Alzheimers Dement 2026;:e71999** ([doi:10.1002/alz.71999](https://doi.org/10.1002/alz.71999),
PMC13774030, aberto; texto completo lido pelo E-utilities do PMC). 143 casos contra 301 controles de
ascendência chinesa do 1000 Genomas. Texto literal:

> *The three loci reported by the European sCJD GWAS were also examined here: rs1799990 (PRNP codon
> 129) gave p = 0.078 and the variant carrying the European PRNP signal p = 0.14, while the European
> lead variants at STX6 and GAL3ST1 gave p = 0.58 in both cases. At PRNP this reflects the near
> absence of codon 129 variation in this cohort, 140 of the 143 patients being MM, whereas at STX6
> and GAL3ST1 the European lead variants are of similar frequency here and in Europeans.*

O artigo **declara o próprio poder**, mas no limiar de descoberta:

> *Power calculations indicated ≥80% power only for variants with OR ≥ 2.40 at MAF = 0.50, leaving
> variants with modest effects undetectable.*

`scripts/poder.py` reproduz esse número como **controle positivo** (2,469 contra 2,40 publicada, erro
de 2,9%; o método do artigo não é declarado) e então faz a conta que falta — a do limiar de
**replicação** de um locus declarado de antemão, α 0,05 bilateral, com os efeitos europeus
conferidos no próprio arquivo GCST90001389 por este repositório:

| Locus | OR europeia | p na coorte chinesa | OR detectável a 80% de poder, α 0,05 | Poder para a OR europeia |
|---|---|---|---|---|
| STX6 (rs3747957) | 1,16 | 0,58 | **1,50** | **18%** |
| GAL3ST1 (rs2267161) | 1,18 | 0,58 | **1,54** | **19%** |

> **Portanto: p = 0,58 nos dois loci não é falha de replicação. É o resultado esperado de um teste
> com 18% de poder.** O artigo é cuidadoso onde importa — reporta λ_GC 0,976 e intercepto do LDSC
> 0,987 (EP 0,007), sem sinal de inflação, apesar dos controles do 1000 Genomas — e a lacuna é só
> esta: o poder publicado é o da descoberta, e o parágrafo da replicação não traz o dele.

### 5.4 Há um MR de sintaxina-6 no líquor para a sCJD, em preprint

**Puerta R, Garcia-Gonzalez P, de Rojas I e col.** *Human CSF proteogenomics links genetic variation
to neurodegenerative disease proteins.* Preprint, [doi:10.64898/2026.02.12.26345733](https://doi.org/10.64898/2026.02.12.26345733).
7.092 proteínas SomaScan em 1.259 pessoas. **Só o resumo foi aberto**; o texto completo não estava
disponível na página do preprint. O resumo diz: *"Mendelian randomization prioritised causal
proteins: … STX6 (Creutzfeldt Jacobs disease)"*.

> **Efeito no programa:** é a mesma direção do que este repositório já mediu por outra rota — o alelo
> de risco anda com **mais** sintaxina-6 no líquor, +0,121 DP, PP.H4 0,980
> (`../proteina_gal3st1/RELATORIO.md`). Não é a pergunta da Camada A, que é o **nível da proteína em
> quem tem a doença**, não o instrumento genético. Entra no pré-registro da Camada A como arte prévia
> adjacente e, no dossiê, como terceira rota sobre o mesmo elo. Como só o resumo foi lido, nada aqui
> se apoia num número dele.

### 5.5 Hummerich 2024 tem análise de poder — só não a aplica aos nossos loci

Relido o artigo inteiro, incluindo as tabelas suplementares s015–s023, na segunda passada. A frase
**imediatamente anterior** à citação-chave de §2.1 é:

> *We also calculated the power of the study based on 3773 samples and a genome-wide significance
> level of 5x10-8 using the additive model with a range of effect sizes and minor allele frequencies.
> Plotting the most significant SNP (PRNP; rs1799990) and the lead SNPs of the suggestive association
> signals (HDHD5, rs4819962; FHIT, rs2366847; EREG, rs11727991) resulted in rs1799990 achieving full
> power and the three lead SNPs being borderline achieving a power value of ~0.7–0.8 (S11 Fig).*

Ou seja: existe uma grade de poder × tamanho de efeito × MAF a n = 3.773, que é exatamente a máquina
de um efeito mínimo detectável em qualquer frequência — **inclusive a 0,42 do líder do STX6** — e ela
nunca é aplicada a STX6 nem a GAL3ST1. As S7 e S8 Tables, de genes por MAGMA em vias de esfingolipídeo
e de tráfego intracelular, também **não** listam nenhum dos dois.

> **Efeito no programa:** a afirmação de §2.1 continua verdadeira na letra — não há estimativa, IC,
> MDE nem equivalência **para STX6 e GAL3ST1** em Hummerich 2024. Mas dizer que "o tamanho do que esse
> GWAS não consegue ver não existe em lugar nenhum" é forte demais: a figura que produziria esse
> tamanho está publicada, só não foi apontada para os nossos loci. O `PROGRAMA.md` foi corrigido para
> dizer isso. Achado da revisão fria independente deste PR; registro aqui porque o portão não o tinha
> visto na primeira passada.

### 5.6 Nota de plataforma que entra no plano da Camada A

No mesmo artigo de Mravinacová 2020 que confirma a presença de STX6 no painel *Cell Regulation*, o
painel detecta cerca de **49 das 92 proteínas** no líquor total. Não é o mesmo lote nem o mesmo
estudo, então não é um número sobre Bentivenga 2026 — mas dá peso concreto à ressalva de limite de
detecção que o pré-registro da Camada A já tinha de declarar, e por isso entra escrita nele.
