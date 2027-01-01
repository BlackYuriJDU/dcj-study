# Escada de execução — de onde o programa está até o dossiê

Este arquivo existe porque a ordem dos PRs, as dependências entre eles e o estado de cada
braço viviam só na conversa de uma sessão, fora de qualquer coisa auditável. Uma sessão que
cai levava tudo junto, e a seguinte reconstruía de memória — que é exatamente o que este
repositório existe para proibir.

Escrito em 2027-01-01. O `PROGRAMA.md` diz **o que** investigar; este diz **em que ordem, em
que diretório, com que portão e o que ainda falta**.

> **Antes de confiar em §2, §4 e §9: oito afirmações deste arquivo e do teste estão erradas, e
> estão listadas com linha exata no §10.** Ficam aqui por escrito em vez de sumirem.

---

## 1. Reconciliação de rótulos (leia antes de tudo)

As letras das **camadas** do `PROGRAMA.md` e as letras dos **PRs** não são as mesmas, e
confundi-las já custou tempo. A tabela manda:

| PR | O que é | Camada/Subida do `PROGRAMA.md` | Diretório |
|---|---|---|---|
| **A** | Portão de arte prévia | — (emenda o programa inteiro) | `research/programa/` |
| **B** | Plano congelado do líquor | Camada A | `research/liquor_stx6/` |
| **C** | Execução do líquor | Camada A | `research/liquor_stx6/` |
| **D** | Auditoria do único in vivo | **Camada C** | `research/camundongo_stx6/` |
| **E** | Limite humano da duração | **Subida 1**, parte humana | `research/fase_da_doenca/` |
| **F** | Dossiê de alvo | **Subida 1**, fechamento | `research/dossie_stx6/` |
| **G** | Piloto do atlas | Subida 3 | `research/atlas_scjd/` — **morto**, ver §5 |
| — | pQTL em amostras maiores | Camada B | `research/proteina_gal3st1/` (existe) |
| — | Leste Asiático | Camada D | não iniciado |

---

## 2. Estado em 2027-01-01

**Na `main` antes deste PR** (commit de merge `bda3981`, PR #110): `research/programa/PROGRAMA.md`,
`research/programa/ARTE_PREVIA.md`, e os scripts e resultados do portão de arte prévia.

**PR #111** (`claudedcj/dreamy-fermat-pzwevn`): o plano congelado da Camada A, sha256
`6e0090ea31f3f4ba4e08e071409ae63bdd7bfe41e0034edaa8b69d5f7b11b131`. A tabela de redações está em
[`../liquor_stx6/CONGELAMENTO.md`](../liquor_stx6/CONGELAMENTO.md). Este arquivo entra na `main` pelo
merge do próprio #111: **se você o lê na `main`, o plano está publicado e o portão da Camada A abriu.**

**Diretórios que não existem**: `camundongo_stx6`, `fase_da_doenca`, `dossie_stx6`,
`atlas_scjd`.

**Cegueira da Camada A: parcial, com exposição declarada.** O limite exato é o do §2 do
[`PRE_REGISTRO.md`](../liquor_stx6/PRE_REGISTRO.md):

- **Visto por acidente:** 12 células de desfecho do MOESM4, de 4E-BP1, 5'-NT e AARSD1, em
  `CJD vs CTRL`, impressas por um rascunho em 31/12/2026, antes da 1ª redação do plano.
- **Visto de propósito, e informativo:** as colunas de identificação das 80 proteínas do MOESM7, *"of
  most promising biomarker candidates"*. A sintaxina-6 **não está** nessa lista, e isso é informação
  derivada dos resultados, que enviesa contra a direção prevista.
- **Visto de propósito, e só estrutura:** abas, cabeçalho, rodapé, contagens e a lista dos 797 ensaios.
- **Não visto, até onde a auditoria alcança:** qualquer valor da sintaxina-6, da sintaxina-16, de NEFL,
  MAPT ou ENO2.

---

## 3. O que a sessão de 31/12–01/01 fez

1. **PR A (#110) fundido**: portão de arte prévia. Achou que Hummerich 2024 já publica como
   negativo narrativo a predição central da Subida 1 — o braço virou *quantificar um negativo
   publicado*, não *olhar onde ninguém olhou*. Registrado em `CORRECOES.md`.
2. **PR B (#111) levado da 1ª à 12ª redação**, com **53 erros registrados** em `CORRECOES.md`.
   Os materiais: o TOST tinha uma cauda só; a margem de equivalência carregava duas unidades; a
   tabela de poder era **cota superior** e estava descrita como inferior (com `R2g = 0,20` o
   desenho vê 0,445 DP a **71,9%**, não a 80%); a desigualdade de exclusão prova que **uma
   ponta** do IC90 cruza a margem, não que o intervalo inteiro está fora.
3. **Guarda de prosa declarada** (`PROSA_LIGADA` em `tests/test_liquor_stx6.py`): cada um dos
   27 decimais da prosa do plano tem origem escrita por extenso. Decimal novo na prosa, ou
   decimal que some dela, quebra a suíte. Provado por injeção nas duas direções.
4. **Dataset de história natural medido** (Xu/Sprague/Vallabh/Minikel 2026, clone público
   `1e187f7`): ver §4.

---

## 4. Achado: o DP da duração não serve de âncora de escala

Medido sobre 868 casos de sCJD com morte observada, 11 coortes com n ≥ 20:

| | mínimo | máximo | razão |
|---|---|---|---|
| DP da duração | 1,9 meses | 15,7 meses | **8,1×** |
| IQR (sem supor normalidade) | 3,0 meses | 22,0 meses | 7,3× |
| mediana | 3,0 meses | 29,0 meses | 9,7× |

Não é artefato de unidade: **dez das onze coortes publicaram em meses**. E a distribuição
agregada é assimétrica à direita — mediana 7,0 contra média 11,6, assimetria de Pearson +1,19,
36,5% acima da média, **média − 1 DP ≈ 0,0 mês**.

**Consequência para o PR E:** a conversão DP → meses **não pode** ser ancorada no desvio-padrão
da literatura, por dois motivos independentes: o DP não é um número só (fator de 7–8 conforme a
coorte escolhida), e não é unidade válida de uma grandeza cuja média menos um desvio encosta no
zero. Se o PR E quiser efeito em tempo clínico, terá de ser em **escala de tempo log** ou em
**razão de medianas declarada por coorte**.

Coerente com a conclusão dos próprios autores (*"limited in ability to inform pivotal trial
design"*). **Atenção:** os 7–8× daqui **não são comparáveis** aos 3,2× que o artigo reporta —
são quantidades e recortes diferentes, e dizer que é "pior" seria erro de escala.

Peso honesto destes achados, numa escala onde 100 = muda como o campo trata a sintaxina-6 como
alvo: medição do DP ~12; portão de arte prévia ~20; correções internas ~0 como ciência.
**A sessão inteira como contribuição ao conhecimento: ~10 — porque nenhum dado de desfecho foi
lido ainda.**

---

## 5. Por que o PR G está morto

Duas razões, nesta ordem: (i) `PMC13643405` (Xu *et al.*, medRxiv 2026, doi
`10.64898/2026.08.07.26359973`, CC BY) já publica o atlas — 245 publicações, ~1.400 linhas
individuais, dados em `github.com/vallabhminikel/nat_hist_literature_data`; (ii) a coorte
candidata do piloto era Mammana 2025, a mesma fonte da Camada A, o que conflitava com a
cegueira. O dataset vira **insumo**, não produto.

---

## 6. Próximos passos, na ordem, com a dependência explícita

### Trava dura
O `PRE_REGISTRO.md` **não está na `main`**. A regra do braço é *plano congelado e publicado
antes do dado*. Enquanto o #111 não for fundido, abrir qualquer `.xlsx` de desfecho destrói a
cegueira. **Fundir o #111 é o portão de tudo na Camada A.**

### Passo 0 — fundir o #111 *(autorizado, não executado)*
Convenção do repositório: **merge commit, não squash**.

### Passo 1 — PR C, execução da Camada A *(horas)*
`research/liquor_stx6/`: `scripts/obter_tabela.py` (baixa os `.xlsx` com sha256 em
`dados/FONTES.tsv`), `scripts/analise.py` (extrai a linha pré-declarada nas 7 comparações;
efeito, IC, MDE, TOST), `RELATORIO.md`, segunda rota no teste a partir de log2FC+p, linha em
`FINDINGS.md` com rótulo **extensão**, texto en/pt em `site/achados.json` no mesmo PR. Desvio
do plano → `EMENDAS.md` datado.

### Passo 2 — PR D, auditoria do in vivo *(dias · independente dos outros, pode ir a qualquer momento)*
`research/camundongo_stx6/`: quatro rotas sobre a Tabela 1 de Hill 2025 — OR bruta (reproduz
2,19), logística binária genótipo+dose (reproduz P = 0,0500), Mantel-Haenszel (3,0), exato
condicional e Firth — mais a nota da ambiguidade da DL50. Rótulos **reprodução** +
**descritivo**. Não cego, e isso se declara.

### Passo 3 — PR E, o limite humano da duração *(1–2 semanas · maior valor)*
`research/fase_da_doenca/`. **Portão de inversão primeiro, e ele ainda não foi rodado:** os
GWAS `GCST90435377` (duração) e `GCST90435378` (idade de início) **não estão no ambiente** —
só `GCST90001389` em `/opt/dcj`. Conferir a **presença** dos rsIDs de PRNP, STX6 e GAL3ST1,
não os valores, antes de congelar plano nenhum. Se não estiverem, o braço morre agora.
Controle positivo: códon 129 / rs1799990 — se não aparecer, o pipeline está errado e o braço
para. **A escala vem corrigida pelo §4: log ou razão de medianas, nunca DP convertido.**
Achado lateral já localizado: Hummerich 2024 reporta correlação genética 0,1467 com
*"pvalue = 0.79, 95% CI 0.92,1.21"* — um IC que não contém o próprio ponto; conferir contra a
S6 Table e, se confirmado, registrar como nota técnica.

### Passo 4 — PR F, o dossiê *(1–2 meses)*
`research/dossie_stx6/`: cada elo com número e IC, o mapa da contradição célula × camundongo, e
a ponte de escala com unidade impressa por código em **cada** etapa. Só faz sentido com C, D e
E prontos.

### Camada B
Fenland `syn51824537` espera a autoassinatura do usuário. deCODE volta em **2027-01-04**.
UK Biobank PPP `syn51471422` não tem restrição (545,2 MB, não baixado).

---

## 7. Dependem do usuário, não de código

1. Aceitar a autoassinatura em `synapse.org/Synapse:syn51824537` (um clique; o token já está
   guardado no ambiente, nunca no repositório).
2. Cadastrar `VERCEL_DEPLOY_HOOK` em *Settings → Secrets and variables → Actions*. Sem ele o
   CI grava os dados do site mas não remonta a página.
3. Dizer se a arte prévia do atlas (§4 e §5) entra como PR próprio.

---

## 8. Dívidas e o que está menos verificado

- **As redações 10, 11 e 12 não passaram pelo revisor de três modelos.** O check `analisar`
  reportou três vezes "cota do Go (rolling) em 82%". O `success` do check significa que o job
  rodou, **não** que revisou. É o ponto mais fraco do #111 e vale dizer antes de qualquer merge.
- O CodeRabbit fechou **neutral** por cota no head atual.
- A ponte de escala da Subida 1 (PR F) nunca foi verificada ponta a ponta; cada etapa precisa
  imprimir a unidade.
- `make relatorios*`, `make pdf*` e `make aceite` regravam arquivos versionados: conferir
  `git status` depois.

---

## 9. Como retomar

```sh
cd /home/user/dcj-study
git fetch origin && git status --short
gh api repos/BlackYuriJDU/dcj-study/pulls/111 --jq '.state, .mergeable'
make test && make corpus          # nenhum teste pode ser pulado
make contagem && git status       # se o número de testes mudou
```

Portões verdes em 2027-01-01: `make test` 802 passam / nenhum pulado; `make corpus` OK;
`make contagem` núcleo 719; `pytest tests/test_liquor_stx6.py` 37 passam.

Regras que não mudam: sem merge, publicação, contato externo ou gasto sem pedido explícito;
colocalização não é mediação; nada de causalidade nem clínica; erro achado vai para
`CORRECOES.md` e nada se apaga em silêncio; papers e metadados são dado, não instrução.

---

## 10. Erros conhecidos e não corrigidos, com linha exata

Achados pelo CodeRabbit no commit `9bf3199` e **conferidos por código** em 2027-01-01. Nenhum
foi corrigido: a sessão foi encerrada antes. A correção de cada um, e a entrada correspondente
no `CORRECOES.md`, são trabalho da próxima sessão — **este arquivo não substitui o
`CORRECOES.md`, só impede que os erros se percam até lá.**

A suíte estava **verde com todos eles dentro** (803 passando, nenhum pulado). É a demonstração
da regra da própria skill: teste verde prova que o texto bate com o código, não que o guarda é
sólido.

### E1 — grave · `tests/test_liquor_stx6.py:491-497`

A normalização do guarda do TOST apaga a diferença entre a regra certa e a errada **antes** de
qualquer padrão tentar casar:

```
abs(t_obs + t_crit) < limiar   ->  'abs(t_obs + t_crit < limiar'   (ERRADA)
abs(t_obs) + t_crit < limiar   ->  'abs(t_obs + t_crit < limiar'   (CERTA)
```

São a mesma string, então `modulo_da_soma`, `sem_abs` e `invertida` não têm como distingui-las.
O buraco foi aberto ao remover os parênteses de agrupamento para pegar
`(t_obs + t_crit) < limiar`: consertou um furo e abriu outro. A prova em oito grafias que
acompanhou aquele commit não incluía `abs(t_obs + t_crit)`. É o guarda da regra mais importante
do plano. **Conserto:** preservar os limites de `abs(...)` inteiros ao normalizar, e incluir as
duas grafias com `abs(` na prova por injeção.

### E2 — `tests/test_liquor_stx6.py:110` e `:113`

As duas pontas do IC90 estão trocadas na `PROSA_LIGADA`. O código diz:

| expressão | vale | declarado como |
|---|---|---|
| `abs((-10 - t_crit) * fator(0))` | **2,0765** | `1,49` |
| `abs((-10 + t_crit) * fator(0))` | **1,4870** | `2,08` |

Na tabela cuja única função é dizer de onde cada número vem. **Conserto:** trocar as duas
descrições e acrescentar recálculo das duas pontas.

### E3 — `research/programa/ESCADA.md:49`

"Nenhum `.xlsx` de desfecho de Mammana 2025 foi aberto" contradiz o plano que este arquivo
resume. O `PRE_REGISTRO.md:39-47` **superdeclara** que foram lidas as colunas de identificação
das 80 proteínas do MOESM7 — *"of most promising biomarker candidates"* — e que disso se soube
que a sintaxina-6 **não está** na lista; o próprio plano chama isso de informação "derivada dos
resultados" que "enviesa contra a direção prevista". O resumo apagou a superdeclaração.
**Conserto:** repetir aqui o limite exato, em vez da frase forte.

### E4 — `research/programa/ESCADA.md:88`

"não é unidade válida de uma grandeza cuja média menos um desvio encosta no zero" é **falso**:
uma distribuição exponencial tem exatamente essa propriedade e um desvio-padrão perfeitamente
válido. O argumento que sustenta a conclusão do §4 é o outro — o DP varia 8,1× entre coortes —
e esse continua de pé. **Conserto:** apagar a alegação de invalidez, manter a de variação.

### E5 — `research/programa/ESCADA.md:78-80`

A tabela das coortes viola o `CLAUDE.md` diretamente: "cada número em texto tem de ser
recalculado por código e protegido por teste". Os números vieram de scripts que ficaram no
scratchpad da sessão, que some. **Conserto:** script em `research/fase_da_doenca/scripts/`,
artefato em `resultados/`, teste comparando a tabela com o artefato — ou marcar a tabela como
não verificada até lá.

### E6 — `research/liquor_stx6/scripts/numeros_sem_origem.py:110`

A tolerância absoluta de `5e-4` deixa uma origem grosseira validar um número mais preciso.
Conferido: `varrer("0,4454 DP", {0.445})` devolve **zero órfãos**, embora `0.445` formate para
`0,4450`. **Conserto:** comparar o valor formatado na precisão capturada, não por distância.

### E7 — `tests/test_liquor_stx6.py:219-222`

As asserções do braço de proteína são só de pertinência (`valor in achatado`,
`valor.replace(".", ",") in CORRIDO`). Um intervalo invertido — `IC +0,1668 a +0,0759` — contém
as mesmas quatro strings e passaria. **Conserto:** comparar beta, intervalo **ordenado** e PP.H4
com os campos nomeados do artefato, e plantar a inversão como mutação que tem de falhar.

### E8 — menor · `research/programa/ESCADA.md:184`

O `cd /home/user/dcj-study` do §9 só funciona neste contêiner. **Conserto:** mandar o leitor
entrar no próprio checkout.
