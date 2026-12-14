# STX6 em monócitos estimulados: o que sobrevive às tentativas de refutação

**Data:** 14/12/2026 · **Tipo:** reanálise e extensão de estatística resumida; exploratória. O plano
(`PLANO.md`, commit 06f50bb) foi fixado antes de rodar A–D. O bloco estimulado continua pós-hoc (escolhido
depois do Open Targets 26.12), e o cenário S3 da simulação foi acrescentado depois de ver B (marcado **pós-plano**).
**Base:** `main` em aace0ef. **Revisão humana de genética estatística:** pendente (issue #5).

## 1. Resposta curta

1. A colocalização do sinal de sCJD em STX6 (líder rs11586493, b37 180.961.245) com o eQTL de STX6 em
   **monócitos do Fairfax com LPS 2 h** é **robusta** na grade de 24 configurações do SuSiE (PP.H4 de 0,82 a 0,98),
   e o SuSiE tem poder adequado ali (0,84 na simulação). É **um estudo, uma condição**.
2. **Não há demonstração de "eQTL de resposta".** Nenhum dos 8 contrastes estímulo × repouso chega a |z| ≥ 3
   com a regra fixada (ρ = 0); o maior é Fairfax IFNγ, −2,80. Os 8 vão no mesmo sentido (efeito mais negativo com
   estímulo), mas os contrastes de um estudo dividem o mesmo grupo naive e não são independentes.
3. **Fairfax IFNγ 24 h** tem **dois sinais**: o eQTL no líder do GWAS continua com z −4,21 depois de condicionar
   no líder do eQTL (r 0,40). O SuSiE só vê o sinal compartilhado sem o filtro de pureza (frágil: PP.H4 0,002–0,91).
   Num modelo de dois sinais ajustado aos dados (S3, pós-plano), o SuSiE perde o compartilhado em 36% das réplicas.
   Leitura: **compatível com um sinal compartilhado mais outro distinto; indeterminado**.
4. **Nedelec Salmonella**: o eQTL no líder do GWAS some ao condicionar no líder do eQTL (z −0,69; r 0,76), o
   SuSiE teria poder (0,90) e não acha H4 → **pesa contra variante compartilhada**, com uma ressalva séria: o
   condicional conjunto inverte o sinal (+4,91), o que indica LD do painel europeu inadequado para o Nedelec
   (ancestralidade mista).
5. **Nedelec Listeria**: poder 0,43 → a falta de H4 no SuSiE **não informa**. Indeterminado.
6. **Literatura:** nenhum artigo encontrado descreve o eQTL de STX6 em monócitos estimulados ligado ao risco de
   sCJD. Küçükali 2025 olhou micróglia (Young, MiGA) e células cerebrais, e achou o efeito específico de
   oligodendrócitos; não usou monócitos estimulados. O Open Targets já mostra a colocalização; a contribuição
   possível é a análise escrita, com as refutações acima.

## 2. Resultados por pergunta

### Q1 (A): grade de sensibilidade — `resultados/a_grade.tsv`, `a_resumo.tsv`

L ∈ {5, 10} × cobertura ∈ {0,95; 0,99} × pureza ∈ {0,5; 0} × p12 ∈ {10⁻⁵; 5×10⁻⁶; 10⁻⁶}.

| Conjunto | PP.H4 mín–máx | Config. sem CS | Classe |
|---|---|---|---|
| CommonMind, ROSMAP, BrainSeq (cérebro) | 0,82–0,98 | 0/24 | robusta |
| Fairfax LPS 2 h | 0,82–0,98 | 0/24 | **robusta** |
| Fairfax IFNγ 24 h | 0,002–0,91 | 0/24 | frágil (só com pureza 0 e p12 ≥ 5×10⁻⁶) |
| Nedelec Listeria | 0,30–0,81 | 12/24 | frágil (CS só sem pureza) |
| Nedelec Salmonella | 0,02–0,42 | 0/24 | nula |
| Fairfax naive | 0,000 | 0/24 | nula (H3) |
| 7 naive, Fairfax LPS 24 h, Quach LPS 6 h, Alasoo IFNγ e Salmonella | ≤ 0,20 | 12/24 ou 24/24 | nula ou sem resposta |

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
| Nedelec Salmonella | −5,87 | rs2225332 (0,76) | −0,69 | −4,09 | explicado por outra variante; condicional conjunto nos 2 CS: +4,91 (inconsistente) |
| Fairfax naive | −3,76 | rs2331902 (−0,31) | −1,63 | +6,29 | explicado por outra variante |
| Fairfax LPS 24 h | −1,71 | rs17302207 (0,13) | −1,40 | −2,27 | sem sinal relevante |

Fairfax naive e LPS 24 h foram acrescentados ao escrever o script, antes de rodar.

### Q3 (C): simulação — `resultados/c_resumo.tsv`, `c_resumo_s3.tsv`

200 réplicas por célula, LD do painel, n real, ajuste do GWAS real, semente 20261214. "Poder" = fração com PP.H4
do coloc.susie ≥ 0,8 (IC 95% de Wilson).

| Conjunto | S1: variante compartilhada | S2: variante distinta (falso positivo) | S3 pós-plano: compartilhada + distinta | Leitura (regra) |
|---|---|---|---|---|
| Fairfax LPS 2 h | 0,84 (0,78–0,88) | não se aplica (líder do eQTL em r 0,998) | não se aplica | queda seria informativa; não houve queda |
| Fairfax IFNγ 24 h | 0,99 (0,96–1,00) | 0,00 (0,00–0,02) | 0,64 (0,57–0,70) | contra **um** sinal compartilhado; com dois sinais, perder o compartilhado é plausível |
| Nedelec Listeria | 0,43 (0,36–0,49) | 0,10 (0,06–0,14) | 0,21 | **não informativa** |
| Nedelec Salmonella | 0,90 (0,85–0,93) | 0,04 (0,02–0,08) | 0,13 | informativa: o nulo pesa contra variante compartilhada |

O ABF chega a 0,8 com mais frequência que o SuSiE em todas as células (por exemplo, Listeria S2: 0,20 × 0,10):
é mais permissivo e dá mais falsos positivos quando há variantes em LD moderado. No S3 de Salmonella o λ conjunto
do líder do GWAS é quase 0 (a condicional dá −0,69), então S3 ≈ S2 ali; S3 só é informativo no IFNγ.

A simulação usa o mesmo LD na geração e no ajuste. Nos dados reais o LD da amostra difere do painel, o que reduz o
poder real: os números são um teto.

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

Nenhum contraste passa a regra. Com ρ̂, os dois do Fairfax passariam, mas ρ̂ mistura sobreposição de doadores
com sinal genético compartilhado em LD (por isso 0,82 é provavelmente alto demais) e não foi fixado como critério.
No Fairfax naive o alelo de risco já reduz STX6 no líder (z −3,76), mas B mostra que isso é sombra de outra
variante (rs2331902). LPS 24 h volta perto de zero: se há efeito de estímulo, ele é transitório.

## 3. Certeza por alegação (estilo GRADE)

| Alegação | Tipo | Certeza | Por quê |
|---|---|---|---|
| A variante de risco de sCJD em 1q25 é a mesma que regula STX6 em monócitos do Fairfax com LPS 2 h | extensão | **baixa** | robusta na grade e com poder; mas um estudo, pós-hoc, microarray de uma sonda, LD de painel |
| O alelo de risco reduz STX6 em monócitos estimulados e aumenta no cérebro | extensão | baixa | sentido consistente nos conjuntos estimulados; a colocalização só se sustenta em um |
| O efeito depende do estímulo (eQTL de resposta) | hipótese | **muito baixa** | nenhum contraste passa a regra fixada |
| Replicação em dois estudos (Fairfax e Nedelec) | — | **não sustentada** | Listeria sem poder; Salmonella contra (com ressalva de LD) |
| IFNγ: sinal compartilhado mais outro distinto | hipótese | muito baixa | condicional sugere; SuSiE frágil; S3 é pós-plano |

## 4. Ameaças à validade (red team interno)

- **LD de painel:** todas as análises usam 503 europeus do 1000G. Nedelec (ancestralidade mista) é o mais
  afetado; o condicional conjunto inconsistente em Salmonella é o sintoma.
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

## 6. Literatura conferida (14/12/2026)

PubMed: `STX6 AND (monocyte OR macrophage OR microglia OR eQTL OR colocalization)` (16 resultados) e
`STX6 AND (prion OR Creutzfeldt-Jakob OR progressive supranuclear palsy)` (34); OpenAlex semântico. Lidos com essa
pergunta: Küçükali 2025 (Brain, doi:10.1093/brain/awaf032, texto completo), Jiang 2024 (Neurobiol Dis,
doi:10.1016/j.nbd.2024.106599, resumo), Hill 2025 (Acta Neuropathol, doi:10.1007/s00401-025-02946-8, resumo),
Jones 2024 (Neurobiol Dis, doi:10.1016/j.nbd.2023.106363, resumo), Farrell 2024 (Nat Commun,
doi:10.1038/s41467-024-52025-x, resumo). Nenhum descreve o eQTL de STX6 em monócitos estimulados. A busca não é
exaustiva; suplementos não foram lidos.

## 7. Reprodução

```
cd research/onda2_stx6/nota
python3 a_grade_sensibilidade.py     # ~20 s com 4 núcleos
python3 b_condicional.py             # ~20 s
python3 c_simulacao_poder.py 200     # ~4 min (S1, S2)
python3 c_simulacao_poder.py 200 S3  # ~4 min (pós-plano)
python3 d_interacao.py               # ~10 s
```

Testes: `tests/test_nota_stx6.py` (condicional contra regressão conjunta, z de interação, raiz do LD, Wilson,
classificação da grade). Itens STREGA: fontes e builds (§2 de `../RELATORIO.md`), alelos (harmonização pelos dois
alelos, `pipeline/lib/harmoniza.py`), LD e n (acima), testes múltiplos (regras fixadas, Bonferroni na interação).
