# Pré-registro: a sintaxina-6 no líquor de quem tem sCJD

Escrito em 31/12/2026, **antes** de ler qualquer valor de desfecho dos anexos. Congelado por sha256 em
`CONGELAMENTO.md` e publicado na `main` antes de o dado ser aberto.

Rótulo: **extensão**. Nada aqui é causalidade nem clínica. Se houver diferença, ela tanto pode ser
causa quanto consequência da doença, e o produto deste braço é dizer isso com número — não achar sinal.

## 1. A pergunta

Este repositório já mostrou que *o alelo de risco* move a sintaxina-6 no líquor de doadores **sem**
príon: +0,1214 DP por alelo (IC +0,0759 a +0,1668), PP.H4 0,9795
([`../proteina_gal3st1/RELATORIO.md`](../proteina_gal3st1/RELATORIO.md)). Ninguém perguntou se *a
doença* a move.

> **Pergunta primária.** O nível de sintaxina-6 no líquor de pessoas com sCJD definida difere do de
> controles sem doença neurodegenerativa, e de quanto, com intervalo?

## 2. O que eu já vi, antes de congelar (declaração de cegueira)

**Li, e está em `resultados/estrutura.json`, impresso por `scripts/estrutura.py`:** nome das abas,
dimensões, cabeçalho, as três linhas de rodapé, a contagem de linhas por comparação, a lista dos 797
ensaios com UniProt, gene e painel, e o metadado de plataforma da sintaxina-6 e dos controles. O script
tem as quatro colunas de valor (`Log2_Fold_Change (NPX)`, `Beta_Coefficienta`, `P-value`, `Q-valueb`)
numa **lista de recusa**: a cegueira é propriedade do código, não da minha disciplina.

**Não li:** nenhuma célula de log2FC, beta, P ou Q, de nenhuma proteína, em nenhuma das 7 comparações.

**Exposição prévia que precisa ser dita, porque enviesa a direção prevista:**

| O que eu já sabia | De onde | Por que importa |
|---|---|---|
| O alelo de risco anda com **mais** sintaxina-6 no líquor (+0,121 DP) | nosso `../proteina_gal3st1/` | a direção prevista abaixo é a mesma; não é uma previsão independente |
| Randomização mendeliana prioriza STX6 para sCJD a partir de proteoma de líquor | Puerta e col. 2026, preprint [doi:10.64898/2026.02.12.26345733](https://doi.org/10.64898/2026.02.12.26345733), **só o resumo** | é instrumento genético, não estado de doença: outra pergunta, mesma direção |
| Perder o gene no camundongo reduz o risco de instalar a doença | Hill e col. 2025, [doi:10.1007/s00401-025-02946-8](https://doi.org/10.1007/s00401-025-02946-8) | "mais sintaxina-6, mais doença" é a leitura do campo |
| O artigo-fonte **não** reporta a sintaxina-6 | busca literal por `STX6`, `Syntaxin`, `syntaxin` no texto completo: 0 ocorrências | é o que faz deste braço extensão e não reprodução |

## 3. Dado, fixado agora

Bentivenga GM, Mammana A, Gogishvili D e col., **Acta Neuropathol Commun 2026;14(1):14**
([doi:10.1186/s40478-025-02168-9](https://doi.org/10.1186/s40478-025-02168-9), online 15/12/2025,
CC-BY; autoria conferida no Crossref). Olink PEA, 9 painéis Target 96 (828 ensaios, 27 proteínas
repetidas → **797 distintas**), normalização por amostras-ponte com `OlinkAnalyze` 4.2.0, imputação
KNN (k = 3), **NPX em log2**. Grupos: 42 MM(V)1 + 42 VV2 + 42 MV2K = **126 casos** e **42 controles**
não neurodegenerativos.

| Anexo | Papel | sha256 (em `dados/FONTES.tsv`) |
|---|---|---|
| MOESM3 — *Supplementary Table 1* | lista dos 797 ensaios, sem valor nenhum | `07c7d8db…` |
| MOESM4 — *Supplementary Table 3* | **o dado**: 797 × 7 = 5.579 linhas, log2FC, beta, P, Q | `6ef62887…` |
| MOESM7 — *Supplementary Table 6* | anotação de 80 proteínas; a sintaxina-6 **não** está nela | `e01fa7ae…` |

Nada disso é versionado: `scripts/obter_anexos.py` baixa e confere o sha256 de todos os bytes.

## 4. Desfecho primário: um só

- **Proteína:** sintaxina-6 (`STX6`, UniProt **O43752**, painel *Cell Regulation*).
- **Comparação:** `CJD vs CTRL` — **126 contra 42**.
- **Estimativa:** o **beta ajustado**, que o rodapé do próprio anexo declara: *"Beta coefficients from
  the linear model including age, sex, and diagnostic group as covariates are shown"*. O log2FC bruto
  entra como secundário, nunca como primário.
- **Teste:** unilateral, α = 0,05, **sem correção pelas 797**, porque a proteína e a direção estão
  declaradas aqui, antes do dado.
- **Direção prevista:** **maior nos doentes**. Vem da exposição prévia de §2, não de um raciocínio
  independente, e isso fica dito.
- **Réplica de painel:** não há ambiguidade para esta proteína. A sintaxina-6 está em **um** painel só;
  a única proteína do painel inteiro com dois ensaios é a NPPB (`resultados/estrutura.json`).

## 5. Escala e unidade, declaradas antes

NPX é **log2**, e a tabela publica beta e P, **não** o erro-padrão. A conversão para desvio-padrão é,
então, um passo explícito e não uma suposição:

```
SE = s · sqrt(1/n1 + 1/n2)      e      z = beta / SE
⟹  d = beta / s = z · sqrt(1/n1 + 1/n2),  com z = Φ⁻¹(1 − P/2) e o sinal vindo do beta
```

O `s` dessa conta é o **desvio-padrão residual do modelo ajustado** por idade, sexo e grupo — não o
desvio-padrão bruto da amostra. Quem comparar este `d` com um `d` de outra plataforma tem de comparar
com o mesmo `s`. `scripts/poder.py` imprime a tabela: no primário, p = 0,05 equivale a **d = 0,349**;
p = 0,01 a **0,459**; p = 0,001 a **0,586**.

## 6. Efeito mínimo detectável e poder, antes do resultado

Impressos por `scripts/poder.py` (saída em `resultados/poder.json`), poder-alvo 0,80:

| Comparação | n | gl | MDE unilateral α 0,05 | MDE com Bonferroni 797 |
|---|---|---|---|---|
| **sCJD vs CTRL (primário)** | 126 + 42 | 164 | **0,443 DP** | 0,863 DP |
| cada subtipo vs CTRL | 42 + 42 | 80 | 0,543 DP | 1,057 DP |
| subtipo vs subtipo | 42 + 42 | 80 | 0,543 DP | 1,057 DP |

Poder no primário por tamanho de efeito: 0,2 DP → **30%**; 0,3 DP → **52%**; 0,4 DP → **73%**;
0,5 DP → **88%**; 0,6 DP → **96%**.

> **Frase obrigatória no relatório, qualquer que seja o resultado:** um nulo aqui **não exclui** um
> efeito de 0,2 ou 0,3 DP. Com 126 contra 42, o desenho vê menos da metade das vezes um efeito de
> 0,3 DP. O número de referência é 0,443 DP, não zero.

## 7. Equivalência, com a margem declarada agora

- **Δ = 0,443 DP**, que é o próprio MDE do primário: é o que este desenho consegue excluir.
- **Procedimento:** TOST, dois testes unilaterais a 0,05, equivalente a checar se o IC90 inteiro cabe
  em (−Δ, +Δ).
- **Regra dura:** sem este teste, a expressão **"nulo forte" não pode aparecer no relatório**. Um p
  grande sem TOST é "indeterminado", e só.

## 8. Controles, declarados antes de olhar

**Controle positivo — se falhar, o braço para e vira nota.** Três proteínas do painel são marcadores
estabelecidos de sCJD no líquor e **têm** de aparecer aumentadas em `CJD vs CTRL`:

| Proteína | UniProt | Painel |
|---|---|---|
| NEFL (neurofilamento leve) | P07196 | Neuro Exploratory |
| MAPT (tau) | P10636 | Neurology |
| ENO2 (enolase gama, a NSE) | P09104 | Metabolism |

Critério: as três com beta > 0 e **q < 0,05**, e as três no **decil superior** dos 797 betas. Se isso
não acontecer, o que está errado é a minha extração ou o sinal do beta, não a biologia — e nada mais é
interpretado.

**Controle negativo de especificidade — a peça que só existe porque a tabela não é filtrada.** A
**sintaxina-16** (`STX16`, O14662) está **no mesmo painel** *Cell Regulation*, é da mesma família
SNARE, e **não** tem sinal de GWAS na sCJD. Declarado antes: se a sintaxina-6 subir e a 16 não, isso é
especificidade; se as duas subirem junto, é efeito de compartimento ou de painel, e a leitura muda.

**Calibração contra o painel inteiro — e é esta a interpretação primária.** No líquor de uma doença
neurodegenerativa rapidamente fatal, muita proteína sobe. Um p pequeno sozinho não distingue
"sintaxina-6 importa" de "tudo sobe". Então, declarado agora:

1. a **distribuição dos 797 betas** em `CJD vs CTRL`;
2. o **percentil** da sintaxina-6 nessa distribuição;
3. a **fração dos 797 com q < 0,05**, que mede o quanto o sinal do painel é inespecífico;
4. um **p empírico**: a fração dos 797 com beta ≥ beta(STX6).

> **Hierarquia de interpretação, fixada antes:** o teste primário diz se há diferença; o **percentil**
> diz se ela significa alguma coisa. Uma sintaxina-6 no percentil 55 é ruído com p bonito. Se mais de
> 30% dos 797 saírem com q < 0,05, o primário passa a ser lido **só** pelo percentil, e isso fica
> escrito no relatório.

## 9. Confundidores e limites de plataforma, declarados

- **O atraso entre início e punção difere por subtipo** — mediana 1,1 mês no MM(V)1 contra 8,0 no MV2K.
  Qualquer proteína que acompanhe progressão vai parecer específica de subtipo. Isso **não** afeta o
  primário (sCJD vs CTRL), mas invalida leitura causal de qualquer diferença entre subtipos.
- **Idade e sexo** já estão no modelo do artigo; o beta primário é o ajustado.
- **Limite de detecção.** No mesmo painel *Cell Regulation*, Mravinacová 2020
  ([doi:10.3390/ijms21249425](https://doi.org/10.3390/ijms21249425)) detecta cerca de **49 das 92**
  proteínas no líquor total. Não é o mesmo lote nem o mesmo estudo, mas dá tamanho ao problema: se a
  sintaxina-6 estiver perto do limite de detecção, o beta é atenuado e o nulo é ainda menos
  informativo. O relatório tem de dizer se o artigo reporta a fração abaixo do limite para essa
  proteína e, se não reportar, que não dá para saber.
- **Imputação KNN (k = 3)** sobre os ausentes: declarada, não corrigível por fora.
- **Uma réplica mantida** quando a proteína está em mais de um painel: não se aplica à sintaxina-6.

## 10. Veredito em três estados, e o que mata a ideia

| Estado | Condição |
|---|---|
| **efeito detectado** | p unilateral < 0,05 **e** percentil ≥ 90 entre os 797 **e** controle positivo passou |
| **limite estreito** | TOST rejeita Δ = 0,443 DP: o efeito, se existe, é menor que isso |
| **indeterminado** | nem um nem outro — e é o desfecho mais provável, dito desde já |

**O que mata a ideia:** controle positivo falhando. **O que a enfraquece sem matar:** sintaxina-6 e
sintaxina-16 subindo igual; ou mais de 30% do painel com q < 0,05.

## 11. Regra de leitura e ordem de execução

1. Baixar os três anexos e conferir o sha256 (`scripts/obter_anexos.py`).
2. Rodar `scripts/estrutura.py` e conferir que a estrutura é a mesma de `resultados/estrutura.json`.
3. **Só então** ler a tabela, e nesta ordem: primeiro os três controles positivos, depois a
   distribuição dos 797, depois a sintaxina-16, e **por último** a linha da sintaxina-6.
4. Qualquer desvio deste plano vai para `EMENDAS.md`, datado, dizendo o que eu já sabia na hora.

## 12. O que este braço não é

Não é mediação, não é causalidade, não é diagnóstico e não é biomarcador. Colocalização não é mediação,
e diferença de nível em doente não é mecanismo. O produto é um número com intervalo onde hoje não há
número nenhum.
