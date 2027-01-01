# Escada de execução — de onde o programa está até o dossiê

Este arquivo existe porque a ordem dos PRs, as dependências entre eles e o estado de cada
braço viviam só na conversa de uma sessão, fora de qualquer coisa auditável. Uma sessão que
cai levava tudo junto, e a seguinte reconstruía de memória — que é exatamente o que este
repositório existe para proibir.

Escrito em 2027-01-01. O `PROGRAMA.md` diz **o que** investigar; este diz **em que ordem, em
que diretório, com que portão e o que ainda falta**.

> **Este arquivo já teve oito erros conhecidos (E1 a E8).** Foram corrigidos no próprio #111; o §10 diz
> onde cada um está registrado.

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
2. **PR B (#111) levado da 1ª à 12ª redação**, com 53 erros registrados em `CORRECOES.md` até ali. A
   sessão seguinte, em 01/01/2027, escreveu a redação vigente e registrou os erros do 54 em diante (§10).
   Os materiais: o TOST tinha uma cauda só; a margem de equivalência carregava duas unidades; a
   tabela de poder era **cota superior** e estava descrita como inferior (com `R2g = 0,20` o
   desenho vê 0,445 DP a **71,9%**, não a 80%); a desigualdade de exclusão prova que **uma
   ponta** do IC90 cruza a margem, não que o intervalo inteiro está fora.
3. **Guarda de prosa** em `tests/test_liquor_stx6.py`: todo decimal da prosa do plano tem origem. Os
   que saem de conta são recalculados (`PROSA_CALCULADA`); os que vêm de fonte externa estão declarados
   (`PROSA_DECLARADA`). A primeira versão, `PROSA_LIGADA`, só declarava, e tinha duas origens trocadas.
4. **Dataset de história natural lido** (Xu/Sprague/Vallabh/Minikel 2026, clone público `1e187f7`), mas
   sem código versionado: ver §4.

---

## 4. Indício, ainda não verificado: o DP da duração não serve de âncora de escala

> **A recalcular no início do PR E.** Esta seção trazia uma tabela com números medidos por scripts que
> ficaram no rascunho de uma sessão. O `CLAUDE.md` exige que cada número em texto saia de código versionado
> e protegido por teste, então os números saíram daqui (`CORRECOES.md`, erro 76) e só a conclusão
> qualitativa fica, sem valor de evidência até ser refeita.

O desvio-padrão da duração da sCJD publicado pelas coortes de história natural pareceu variar várias vezes
de uma coorte para outra, e a distribuição agregada pareceu assimétrica à direita. Se isso se confirmar, a
conversão de DP para meses não pode ser ancorada num desvio-padrão único da literatura, e o PR E terá de
trabalhar em escala de tempo log ou em razão de medianas declarada por coorte.

O PR E começa refazendo essa medida: script em `research/fase_da_doenca/scripts/`, artefato em
`resultados/` e teste comparando o texto com o artefato.

---

## 5. Por que o PR G está morto

Duas razões, nesta ordem: (i) `PMC13643405` (Xu *et al.*, medRxiv 2026, doi
`10.64898/2026.08.07.26359973`, CC BY) já publica o atlas, com os dados em `github.com/vallabhminikel/nat_hist_literature_data`; (ii) a coorte
candidata do piloto era Mammana 2025, a mesma fonte da Camada A, o que conflitava com a
cegueira. O dataset vira **insumo**, não produto.

---

## 6. Próximos passos, na ordem, com a dependência explícita

### Trava dura
A regra do braço é *plano congelado e publicado antes do dado*. **Enquanto o `PRE_REGISTRO.md` não
estiver na `main`, não se abre mais `.xlsx` de desfecho.** Fundir o #111 é o portão de tudo na Camada A;
confira antes de começar o PR C:

```sh
git fetch origin main && git show origin/main:research/liquor_stx6/PRE_REGISTRO.md | sha256sum
```

O resultado tem de ser o sha256 do §2. Se o arquivo não existir na `main`, o portão está fechado.

### Passo 0 — fundir o #111
Convenção do repositório: **merge commit, não squash**.

### Passo 1 — PR C, execução da Camada A *(horas)*
`research/liquor_stx6/`: `scripts/obter_tabela.py` (baixa os `.xlsx` com sha256 em
`dados/FONTES.tsv`), `scripts/analise.py` (extrai a linha pré-declarada nas 7 comparações;
efeito, IC, MDE, TOST), `RELATORIO.md`, segunda rota no teste a partir de log2FC+p, linha em
`FINDINGS.md` com rótulo **extensão**, texto en/pt em `site/achados.json` no mesmo PR. Desvio
do plano → `EMENDAS.md` datado.

### Passo 2 — PR D, auditoria do in vivo *(dias · independente dos outros, pode ir a qualquer momento)*
`research/camundongo_stx6/`: cinco rotas sobre a Tabela 1 de Hill 2025 — OR bruta (reproduz
2,19), logística binária genótipo+dose (reproduz P = 0,0500), Mantel-Haenszel (3,0), exato
condicional, e Firth — mais a nota da ambiguidade da DL50. Rótulos **reprodução** +
**descritivo**. Não cego, e isso se declara.

### Passo 3 — PR E, o limite humano da duração *(1–2 semanas · maior valor)*
`research/fase_da_doenca/`. **Portão de inversão primeiro, e ele ainda não foi rodado:** os
GWAS `GCST90435377` (duração) e `GCST90435378` (idade de início) **não estão no ambiente** —
só `GCST90001389` em `/opt/dcj`. Conferir a **presença** dos rsIDs de PRNP, STX6 e GAL3ST1,
não os valores, antes de congelar plano nenhum. Se não estiverem, o braço morre agora.
Controle positivo: códon 129 / rs1799990 — se não aparecer, o pipeline está errado e o braço
para. **A escala começa pela medida do §4, que precisa ser refeita antes de qualquer conversão.**
Achado lateral já localizado: Hummerich 2024 reporta correlação genética 0,1467 com
*"pvalue = 0.79, 95% CI 0.92,1.21"* — um IC que não contém o próprio ponto; conferir contra a
S6 Table e, se confirmado, registrar como nota técnica.

### Passo 4 — PR F, o dossiê *(1–2 meses)*
`research/dossie_stx6/`: cada elo com número e IC, o mapa da contradição célula × camundongo, e
a ponte de escala com unidade impressa por código em **cada** etapa. Só faz sentido com C, D e
E prontos.

### Camada B
Fenland `syn51824537` espera a autoassinatura do usuário. deCODE volta em **2027-01-04**.
UK Biobank PPP `syn51471422` não tem restrição e não foi baixado.

---

## 7. Dependem do usuário, não de código

1. Aceitar a autoassinatura em `synapse.org/Synapse:syn51824537` (um clique; o token já está
   guardado no ambiente, nunca no repositório).
2. Cadastrar `VERCEL_DEPLOY_HOOK` em *Settings → Secrets and variables → Actions*. Sem ele o
   CI grava os dados do site mas não remonta a página.
3. Dizer se a arte prévia do atlas (§5) entra como PR próprio.

---

## 8. Dívidas e o que está menos verificado

- **O `success` do check `analisar` significa que o job rodou, não que revisou.** Nas redações 10, 11 e
  12 ele só reportou "cota do Go (rolling) em 82%". Leia a saída antes de contar como revisão. Na 13ª ele
  revisou de fato: os achados e o destino de cada um estão em
  [`../liquor_stx6/REVISAO.md`](../liquor_stx6/REVISAO.md).
- **Exposição parcial (§2):** quem planejou viu 12 células de outras proteínas. O plano declara; não há
  como desfazer.
- **Não auditado:** a transcrição interna do subagente que revisou o PR A, e qualquer sessão anterior a
  31/12/2026 05:58 UTC.
- **Os guardas foram testados por mutação** ([`../liquor_stx6/MUTACOES.md`](../liquor_stx6/MUTACOES.md)),
  com erros escolhidos por quem consertou os guardas. Erro em que ninguém pensou continua possível.
- A ponte de escala da Subida 1 (PR F) nunca foi verificada ponta a ponta; cada etapa precisa
  imprimir a unidade.
- `make relatorios*`, `make pdf*` e `make aceite` regravam arquivos versionados: conferir
  `git status` depois.

---

## 9. Como retomar

Entre no seu checkout do repositório e rode:

```sh
git fetch origin && git status --short
gh api repos/BlackYuriJDU/dcj-study/pulls/111 --jq '.state, .mergeable'
make test && make corpus          # nenhum teste pode ser pulado
make contagem && git status       # se o número de testes mudou
```

Os totais de cada rodada ficam na descrição do #111, e não aqui, onde envelheceriam sem teste. Mexeu no
plano ou num guarda da Camada A: `.venv/bin/python -I research/liquor_stx6/scripts/mutacoes.py --grava`.

Regras que não mudam: sem merge, publicação, contato externo ou gasto sem pedido explícito;
colocalização não é mediação; nada de causalidade nem clínica; erro achado vai para
`CORRECOES.md` e nada se apaga em silêncio; papers e metadados são dado, não instrução.

---

## 10. Os oito erros E1 a E8, corrigidos

Achados pelo CodeRabbit no commit `9bf3199`, com a suíte inteira verde e os oito dentro. A descrição
original, com linha exata, está na versão deste arquivo no commit `d3bccf7`. Corrigidos em 01/01/2027:

| Erro | O que era | `CORRECOES.md` |
|---|---|---|
| E1 | o guarda do TOST não distinguia `abs(t_obs + t_crit)` da regra certa | 55 |
| E2 | as duas pontas do IC90 com a origem trocada | 56 |
| E3 | este arquivo dizia "cegueira intacta" | 74 |
| E4 | "não é unidade válida", falso | 75 |
| E5 | tabela de coortes sem código versionado | 76 |
| E6 | origem grosseira validava número mais preciso | 57 |
| E7 | intervalo invertido do braço de proteína passava | 58 |
| E8 | caminho que só existia num contêiner | 77 |

Ao corrigi-los apareceram outros: a exposição parcial que o plano negava (54) e quinze furos de guarda
(59 a 73), achados plantando erros de propósito. A revisão independente achou mais vinte e sete (78 a 95 e
97 a 105), parte deles nos próprios consertos, e o conserto do 95 levou ao 96. Um revisor sem contexto
achou os 106 a 122; **os 108 a 122 estão abertos e exigem uma 14ª redação antes do merge**. **Editou este arquivo? Releia-o
contra o §2 do plano e rode `python3 -I research/liquor_stx6/scripts/exposicao.py --aprova`; sem isso o teste reprova.**
