# STX6 em monócitos estimulados: o que sobrevive às tentativas de refutação

**Data:** 14/12/2026 · **Tipo:** reanálise e extensão de estatística resumida; exploratória. O plano
(`PLANO.md`, commit 06f50bb) foi fixado antes de rodar A–D. O bloco estimulado continua pós-hoc (escolhido
depois do Open Targets 26.12), e o cenário S3 da simulação foi acrescentado depois de ver B (marcado **pós-plano**).
**Base:** `main` em aace0ef. **Revisão humana de genética estatística:** pendente (issue #5).
**Revisão adversária independente:** feita em 14/12/2026 por um agente separado; achados e correções no §8.
**Errata do plano:** PLANO.md §1 diz "alelo A" como alelo de risco; no GWAS o A tem β −0,149, então o alelo de
risco é o **G**. O código orienta pelo sinal do z do GWAS e não foi afetado.
**Não é pré-registro:** o plano foi fixado antes destas análises, mas três minutos depois de o PR #35 (commit
3f3b657, 00:25 UTC; hoje §5c do [RELATORIO](../RELATORIO.md)) publicar os contrastes do Fairfax sem condicionar. Este autor não os tinha visto, mas não há
como provar cegueira; por isso D é chamado aqui de "regra fixada antes de rodar", não de pré-registrado. A regra
fixa (|z| ≥ 3) deixa os 8 contrastes nulos; o Bonferroni exato sobre 8 dá IFNγ − repouso p 0,040 e LPS 2 h − repouso
p 0,245 (`resultados/d_interacao.tsv`).

**Atualização de 28/12/2026 (plano `PLANO_G.md`):** o microarray tem duas sondas de STX6, e esta nota usa uma. Com a outra, o Fairfax LPS 2 h
**não** passa a regra de robustez (PP.H4 0,73–0,96, sem conjunto credível em 6 de 24; poder 0,45), e o IFNγ 24 h passa
(0,82–0,98). O teste pós-hoc de resposta ao LPS também não se sustenta. Onde se lê "robusta" abaixo, leia-se "com a primeira sonda". Ver §5d do
[RELATORIO](../RELATORIO.md).

## 1. Resposta curta

1. A colocalização do sinal de sCJD em STX6 (líder rs11586493, b37 180.961.245) com o eQTL de STX6 em
   **monócitos do Fairfax com LPS 2 h** é **robusta** na grade de 24 configurações do SuSiE (PP.H4 de 0,82 a 0,98),
   e o SuSiE tem poder adequado ali (0,84 na simulação). É **um estudo, uma condição**.
2. **"eQTL de resposta": inconclusivo.** Nenhum dos 8 contrastes estímulo × repouso chega a |z| ≥ 3 com ρ = 0
   (regra fixada). O mais forte é Fairfax IFNγ, −2,80. O plano chamou o limiar 3 de "≈ Bonferroni para 8", o que
   está errado: o Bonferroni exato para 8 testes bilaterais é 2,73, e o IFNγ passaria (p corrigido 0,04); com
   ρ = 0,3, plausível pela sobreposição de doadores, dá −3,33. A regra fixada vale, mas a evidência contra a
   interação é fraca. 7 dos 8 contrastes vão no sentido de efeito mais negativo com estímulo (o Fairfax LPS 24 h
   vai ao contrário), e os de um mesmo estudo dividem o grupo naive.
3. **Fairfax IFNγ 24 h: indeterminado.** Pela regra do plano, o SuSiE teria poder 0,99 para um sinal compartilhado
   único e, na configuração padrão, dá H3 0,99: isso **pesa contra um único sinal compartilhado**. A condicional
   mostra pelo menos dois sinais: o eQTL no líder do GWAS fica em z −4,21 condicionado ao líder do eQTL (r 0,40) e
   em −3,20 condicionado também a rs2331902 (pós-plano), no limite da regra (≥ 3). O PP.H4 alto sem filtro de
   pureza (0,77–0,91) **não** é o SuSiE achando o sinal compartilhado: vem de um conjunto credível de 43 variantes,
   pureza 0,14, cujo topo é rs2331902 (r −0,31 com o líder do GWAS). Um sinal compartilhado ao lado de outros é
   possível (S3, pós-plano, λ estimado nos mesmos dados: o SuSiE perderia o compartilhado em 36% das réplicas).
4. **Nedelec Salmonella: indeterminado.** Condicionado ao líder do eQTL (r 0,76), o eQTL no líder do GWAS cai para
   −0,69; condicionado ao líder de CS rs2331902, fica em −5,27; o condicional conjunto dá +4,91, com o sinal
   invertido e variância residual 0,16 (o erro de LD é ampliado cerca de 2,5 vezes). A simulação diria que o nulo
   do SuSiE é informativo (poder 0,90; taxa de chamada sob variantes causais distintas, S2, 0,04), mas com LD de painel europeu num estudo de
   ancestralidade mista essas contas não se sustentam.
5. **Nedelec Listeria: indeterminado.** Poder 0,43, e a taxa de chamada de S2 (0,095, condicionada a variantes causais distintas) passa o teto de 0,05 do plano,
   então a regra de poder nem vale aqui. Pela classe do plano, "sem resposta" (sem CS em 12 de 24 configurações).
6. **Literatura:** nenhum artigo encontrado descreve o eQTL de STX6 em monócitos estimulados ligado ao risco de
   sCJD. Küçükali 2025 olhou micróglia (Young, MiGA) e células cerebrais, e achou o efeito específico de
   oligodendrócitos; não usou monócitos estimulados. O Open Targets já mostra a colocalização; a contribuição
   possível é a análise escrita, com as refutações acima.

## 2. Resultados por pergunta

### Q1 (A): grade de sensibilidade — `resultados/a_grade.tsv`, `a_resumo.tsv`

L ∈ {5, 10} × cobertura ∈ {0,95; 0,99} × pureza ∈ {0,5; 0} × p12 ∈ {10⁻⁵; 5×10⁻⁶; 10⁻⁶}.

A classe do plano é a regra fixada: sem resposta se falta CS em alguma configuração; senão robusta se ≥ 0,8 em
todas; senão frágil. A descrição separa "nula" de "frágil" e é **pós-plano**, porque a regra do plano chama de
frágil também um conjunto que nunca colocaliza.

| Conjunto | PP.H4 mín–máx | Config. sem CS | Classe do plano | Descrição (pós-plano) |
|---|---|---|---|---|
| CommonMind, ROSMAP, BrainSeq (cérebro) | 0,82–0,98 | 0/24 | robusta | robusta |
| Fairfax LPS 2 h | 0,82–0,98 | 0/24 | **robusta** | robusta |
| Fairfax IFNγ 24 h | 0,002–0,91 | 0/24 | frágil | ≥ 0,8 só sem pureza com p12 10⁻⁵, ou L 5 com p12 5×10⁻⁶; ver §1 item 3 |
| Nedelec Listeria | 0,30–0,81 | 12/24 | sem resposta | frágil (CS só sem pureza) |
| Nedelec Salmonella | 0,02–0,42 | 0/24 | frágil | nula |
| Fairfax naive | 0,000 | 0/24 | frágil | nula (H3) |
| 7 naive, Fairfax LPS 24 h, Quach LPS 6 h, Alasoo IFNγ e Salmonella | ≤ 0,21 | 12/24 ou 24/24 | sem resposta | nula ou sem resposta |

O mínimo 0,82 do Fairfax LPS 2 h e do cérebro vem de p12 = 10⁻⁶, um prior dez vezes mais cético que o padrão do
coloc.abf. A regra de "robusta" passa por pouco.

### Q2 (B): condicional — `resultados/b_condicional.tsv`

z do eQTL orientado para o alelo de risco do GWAS.

| Conjunto | z no líder do GWAS | Líder do eQTL (r com o líder do GWAS) | z líder GWAS \| líder eQTL | z líder eQTL \| líder GWAS | Veredito (regra) |
|---|---|---|---|---|---|
| Fairfax LPS 2 h | −5,58 | 180.949.628 (0,998) | LD ≈ 1 | LD ≈ 1 | mesmo sinal |
| Cérebro (3) | +6,5 a +10,0 | r 0,986–1,000 | LD ≈ 1 | LD ≈ 1 | mesmo sinal |
| Fairfax IFNγ 24 h | −6,57 | rs12134601 (0,40) | **−4,21** | −4,49 | efeito próprio + outro sinal |
| Nedelec Listeria | −4,39 | rs1411479 (0,76) | −0,65 | −2,89 | explicado por outra variante (a recíproca também é fraca: não se separam bem) |
| Nedelec Salmonella | −5,87 | rs2225332 (0,76) | −0,69 | −4,09 | explicado pelo líder; mas condicionado ao CS rs2331902: −5,27; conjunto nos 2 CS: +4,91 (inconsistente) → indeterminado |
| Fairfax naive | −3,76 | rs2331902 (−0,31) | −1,63 | +6,29 | explicado por outra variante |
| Fairfax LPS 24 h | −1,71 | rs17302207 (0,13) | −1,40 | −2,27 | sem sinal relevante |

Fairfax naive e LPS 24 h foram acrescentados ao escrever o script, antes de rodar. Pós-plano: condicionado ao
líder do eQTL **e** a rs2331902, o líder do GWAS fica em −3,20 no IFNγ, +3,51 no Listeria e +4,83 no Salmonella;
a inversão de sinal nos dois do Nedelec repete o sintoma de LD inadequado. O "z do líder do eQTL" está orientado
pelo sinal do líder do GWAS, não pelo alelo em fase com o risco.

### Q3 (C): simulação — `resultados/c_resumo.tsv`, `c_resumo_s3.tsv`

200 réplicas por célula, LD do painel, n real, ajuste do GWAS real, semente 20261214. "Poder" = fração com PP.H4
do coloc.susie ≥ 0,8 (IC 95% de Wilson).

| Conjunto | S1: variante compartilhada | S2: variantes causais distintas (taxa de chamada) | S3 pós-plano: compartilhada + distinta | Leitura (regra) |
|---|---|---|---|---|
| Fairfax LPS 2 h | 0,84 (0,78–0,88) | 0,87 (0,82–0,91), acima do teto de 0,05 do plano: o líder do eQTL (180.949.628) está em r 0,998 com o do GWAS: são variantes distintas, mas indistinguíveis com esse LD, e a causal do GWAS é desconhecida | não se aplica | a taxa de S2 é o que a simulação dá supondo causais distintas (leia-se: falso positivo nesse cenário); se as causais reais são distintas, esse LD não permite afirmar nem negar; pela letra do plano (teto de 0,05) a leitura de poder fica suspensa, e tratar S2 como sem sentido em LD quase perfeito é **pós-plano**. A grade (A) não depende disso |
| Fairfax IFNγ 24 h | 0,99 (0,96–1,00) | 0,00 (0,00–0,02) | 0,64 (0,57–0,70) | regra do plano: o nulo pesa contra **um** sinal compartilhado. Leitura secundária (S3): com mais de um sinal, perder o compartilhado é plausível |
| Nedelec Listeria | 0,43 (0,36–0,49) | 0,10 (0,06–0,14) | 0,21 | **não informativa**; taxa de S2 acima do teto de 0,05, a regra não vale |
| Nedelec Salmonella | 0,90 (0,85–0,93) | 0,04 (0,02–0,08) | 0,13 | informativa pela regra; mas B mostra LD inadequado (§1 item 4) |

O ABF chega a 0,8 com frequência igual ou maior que a do SuSiE em todas as células (por exemplo, Listeria S2: 0,20 × 0,10):
é mais permissivo e chama mais colocalizações quando as causais são distintas mas em LD moderado. No S3 de Salmonella o λ conjunto
do líder do GWAS é quase 0 (a condicional dá −0,69), então S3 ≈ S2 ali; S3 só é informativo no IFNγ.

A simulação usa o mesmo LD na geração e no ajuste. Os números valem, portanto, sob LD
da amostra igual ao do painel. Nos dados reais o LD da amostra difere do painel; esse descasamento não foi
simulado, então não se sabe quanto (nem em que direção) ele muda o poder e as taxas de S2.

### Q4 (D): interação com o estímulo — `resultados/d_interacao.tsv`

β no líder do GWAS, alelo de risco. Regra: |z_int| ≥ 3 com ρ = 0.

| Contraste | z naive → z estimulado | z_int (ρ = 0) | ρ = 0,5 | ρ̂ (variantes nulas) | z_int(ρ̂) |
|---|---|---|---|---|---|
| Fairfax LPS 2 h − naive | −3,76 → −5,58 | −2,16 | −3,00 | 0,64 | −3,48 |
| Fairfax LPS 24 h − naive | −3,76 → −1,71 | +1,06 | +1,48 | 0,29 | +1,25 |
| Fairfax IFNγ − naive | −3,76 → −6,57 | −2,80 | −3,92 | 0,82 | −6,31 |
| Nedelec Listeria − naive | −1,89 → −4,39 | −1,81 | −2,57 | 0,31 | −2,18 |
| Nedelec Salmonella − naive | −1,89 → −5,87 | −2,05 | −2,85 | 0,04 | −2,09 |
| Alasoo IFNγ − naive | −0,96 → −2,41 | −1,30 | −1,81 | 0,69 | −2,25 |
| Alasoo Salmonella − naive | −0,96 → −2,11 | −0,80 | −1,14 | −0,11 | −0,76 |
| Quach LPS 6 h − naive | −1,76 → −2,03 | −0,68 | −0,93 | 0,39 | −0,86 |

Nenhum contraste passa a regra fixada. O limiar 3 corresponde a Bonferroni para cerca de 18 testes, não 8; com
Bonferroni exato (2,73) o Fairfax IFNγ passa (p corrigido 0,040, coluna `p_bonf8`, pós-plano). Com ρ = 0,3 ele dá
−3,33; com ρ̂ os dois do Fairfax passariam, mas ρ̂ mistura sobreposição de doadores com sinal genético
compartilhado em LD (0,82 é provavelmente alto demais) e não foi fixado como critério. Leitura: **inconclusivo**.
No Fairfax naive o z no líder (−3,76) é sombra de rs2331902 (B), então o contraste mistura dois sinais; um
contraste condicionado a rs2331902 fica como próximo passo. **Atenção:** o §5c do [RELATORIO](../RELATORIO.md) (PR #35,
integrado em 14/12/2026) fez justamente esse contraste condicionado (a 180.994.590 e 181.012.797), com β
padronizado, e achou que só LPS 2 h − repouso passa (0,36 DP, p BH 0,011), com conferência cega concordante.
É uma especificação diferente da deste plano, também pós-hoc; as duas leituras convivem: a regra fixa deste plano,
sem condicionar, é inconclusiva; o teste pós-hoc condicionado sugere um eQTL de resposta ao LPS 2 h, sem
demonstrá-lo, porque depende de tirar o sinal do repouso com LD de referência. LPS 24 h volta perto de zero, mas IFNγ também é de
24 h, então não dá para dizer que o efeito é transitório.

## 3. Certeza por alegação (estilo GRADE)

| Alegação | Tipo | Certeza | Por quê |
|---|---|---|---|
| A variante de risco de sCJD em 1q25 é a mesma que regula STX6 em monócitos do Fairfax com LPS 2 h | extensão | **baixa** | robusta na grade e com poder; mas um estudo, pós-hoc, microarray de uma sonda, LD de painel |
| O alelo de risco reduz STX6 em monócitos estimulados e aumenta no cérebro | extensão | baixa | sentido consistente nos conjuntos estimulados; a colocalização só se sustenta em um |
| O efeito depende do estímulo (eQTL de resposta) | hipótese | **baixa** | nenhum contraste passa a regra fixada; o IFNγ passaria com Bonferroni exato ou ρ = 0,3 |
| Replicação em dois estudos (Fairfax e Nedelec) | — | **não sustentada** | Listeria sem poder; Salmonella indeterminado por LD |
| IFNγ: sinal compartilhado ao lado de outro(s) | hipótese | muito baixa | condicional −3,20 no limite; o H4 sem pureza é artefato; S3 é pós-plano |

## 4. Ameaças à validade (red team interno)

- **LD de painel:** todas as análises usam 503 europeus do 1000G. Nedelec, Quach e BrainSeq têm ancestralidade
  mista (RELATORIO §5). O Nedelec é o mais afetado (sinais invertidos nos condicionais conjuntos); o Quach entra em
  A e D.
- **Ordem de execução:** os scripts foram commitados junto com os resultados (49d885f), não antes deles.
  `d_interacao.py` foi editado depois dos resultados de C, e depois da revisão adversária A, B e D ganharam
  colunas pós-plano (§8).
- **Escala:** Fairfax é microarray (sonda ILMN_2157951), os outros são RNA-seq; β normalizados por conjunto.
- **Dependência:** condições do mesmo estudo têm os mesmos doadores (ou parte deles). A independência conta por estudo.
- **Garden of forking paths:** 19 conjuntos × 24 configurações. A regra de robustez exige todas as 24, o que
  limita a escolha seletiva, mas a escolha dos conjuntos estimulados veio do Open Targets.
- **Relevância biológica:** colocalização não é mediação; não se sabe se monócitos periféricos importam para a
  sCJD, cujo início é considerado cerebral. Hill 2025 mostra que reduzir syntaxin-6 aumenta a infectividade
  associada a células e reduz a secreção de príons em modelos celulares; isso não diz nada sobre monócitos humanos.

## 5. Próximo teste de maior valor

Replicação externa num estudo de eQTL de monócitos estimulados com LPS que não seja o Fairfax (por exemplo, os
dados de Kim-Hellmuth 2017, monócitos com LPS, se disponíveis no eQTL Catalogue ou como estatística resumida) e, para o
Nedelec, LD da própria amostra ou de um painel de ancestralidade compatível. Sem isso, a nota deve dizer
"colocalização em um conjunto estimulado", não "eQTL de resposta".

**Atualização (14/12/2026, plano `PLANO_F.md` registrado antes dos dados):** a replicação no Kim-Hellmuth 2017
(E-MTAB-5631, n = 134 por condição) foi feita. O sentido replica (z no líder do GWAS, alelo de risco: controle
−1,61; LPS 90 min −2,64; LPS 6 h −2,97), condicional à codificação por alelo menor inferida (`PLANO_F.md`, itens 2
e 5). A colocalização fica **sem resposta**: nenhum conjunto de credibilidade do eQTL no controle e no LPS 90 min, e
o SuSiE recusa o LPS 6 h; o poder estimado antes dos dados era 0,43 (`f_poder_kh.py`). A interação LPS 90 min −
controle não passa (z −1,27). Também foi checado que a sonda ILMN_2157951 não contém variante comum em 1000G
(`e_sonda.py`, `resultados/e_sonda.tsv`). O texto para o medRxiv está em `preprint/stx6_mieloide/manuscript.md`.

## 6. Literatura conferida (14/12/2026)

PubMed: `STX6 AND (monocyte OR macrophage OR microglia OR eQTL OR colocalization)` (16 resultados) e
`STX6 AND (prion OR Creutzfeldt-Jakob OR progressive supranuclear palsy)` (34); OpenAlex semântico. Lidos com essa pergunta:
Jones 2020 (Lancet Neurol, doi:10.1016/S1474-4422(20)30273-8, texto completo: eCAVIAR em 48 tecidos do GTEx v7,
efeito em núcleos da base, outros tecidos ausentes ou mais fracos, sem monócitos estimulados), Fairfax 2014
(Science, doi:10.1126/science.1246949, texto principal: STX6 não aparece; suplementos não lidos), Nedelec 2016
(Cell, doi:10.1016/j.cell.2016.09.025, só o resumo), Küçükali 2025 (Brain, doi:10.1093/brain/awaf032, texto completo), Jiang 2024 (Neurobiol Dis,
doi:10.1016/j.nbd.2024.106599, resumo), Hill 2025 (Acta Neuropathol, doi:10.1007/s00401-025-02946-8, resumo),
Jones 2024 (Neurobiol Dis, doi:10.1016/j.nbd.2023.106363, resumo), Farrell 2024 (Nat Commun,
doi:10.1038/s41467-024-52025-x, resumo). Nenhum descreve o eQTL de STX6 em monócitos estimulados. A busca não é
exaustiva; suplementos não foram lidos.

## 7. Reprodução

```
make install && make dados-gwas        # dependências e o arquivo do GWAS (fora do git)
source .venv/bin/activate              # os scripts usam numpy
cd research/onda2_stx6/nota
python3 a_grade_sensibilidade.py     # ~20 s com 4 núcleos
python3 b_condicional.py             # ~20 s
python3 c_simulacao_poder.py 200     # ~4 min (S1, S2)
python3 c_simulacao_poder.py 200 S3  # ~4 min (pós-plano)
python3 d_interacao.py               # ~10 s
python3 g_segunda_sonda.py           # ~3 min (segunda sonda; G6 precisa de rede)
python3 g_confere_R.py               # ~1 min (precisa de Rscript com coloc e susieR)
```

Testes: `tests/test_nota_stx6.py` (condicional contra regressão conjunta, z de interação, raiz do LD, Wilson,
classificação da grade). Itens STREGA: fontes e builds (§2 de `../RELATORIO.md`), alelos (harmonização pelos dois
alelos, `pipeline/lib/harmoniza.py`), LD e n (acima), testes múltiplos (regras fixadas, Bonferroni na interação).

## 8. Revisão adversária (14/12/2026) e o que mudou

Um agente separado revisou código, resultados e esta nota, sem editar nada. Não conseguiu derrubar a colocalização
do Fairfax LPS 2 h. Conferiu como corretos a fórmula condicional (testada contra regressão conjunta), o uso de
`_conjuntos` com R, o desenho da simulação, as sementes, o IC de Wilson e os demais números das tabelas. Achados
aceitos e corrigidos nesta versão:

1. O PP.H4 do IFNγ sem filtro de pureza vinha de um CS difuso (43 variantes, pureza 0,14, topo rs2331902) e tinha
   sido lido como "o SuSiE vê o sinal compartilhado". Corrigido; a condicional a dois sinais (−3,20) entrou como pós-plano.
2. Salmonella: a nota omitia a condicional no líder de CS (−5,27). O veredito passou a indeterminado.
3. O limiar 3 da interação não é Bonferroni para 8 (é 2,73). A regra fixada foi mantida; o desvio e o p corrigido estão expostos.
4. "Os 8 contrastes no mesmo sentido" estava errado: são 7 de 8.
5. A classificação da grade usava classes fora do plano. Agora a classe do plano vem primeiro.
6. O S3 (pós-plano) rebaixava um veredito do plano. Agora a regra do plano vem primeiro e o S3 é leitura secundária.
7. O teto de 0,05 para a taxa de chamada de S2 não tinha sido aplicado ao Listeria. Aplicado.
8. Jones 2020, Fairfax 2014 e Nedelec 2016, listados no plano, não tinham sido conferidos. Conferidos (§6).

Menores, também corrigidos: errata do alelo de risco; as configurações em que o IFNγ passa de 0,8; o máximo 0,203;
"em todas as células"; a coluna de interação em escala z foi removida (o z depende de √n); ancestralidade do Quach
e do BrainSeq; rótulo do z do líder do eQTL; "efeito transitório"; ordem de execução.
