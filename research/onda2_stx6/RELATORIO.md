# Onda 2, E4b: o risco de sCJD em STX6 colocaliza com eQTL de STX6 em monócitos estimulados com LPS, com sentido oposto ao do cérebro; com vários sinais por traço, o resto da replicação some

**Data:** 13/12/2026 · **Tipo:** análise exploratória. O bloco naive foi fixado antes de ver resultados; o bloco estimulado foi acrescentado depois de ver no Open Targets 26.12 que as colocalizações mieloides de STX6 eram só em células estimuladas. · **Base:** `main` em 6bc3e5c.

## 1. Resultado

| Pergunta | Resposta | Natureza |
|---|---|---|
| O sinal de sCJD em STX6 colocaliza com eQTL de STX6 em células mieloides em repouso? | Não. PP.H4 de 0,03 a 0,14 em 7 conjuntos naive (monócitos, macrófagos, micróglia). No Fairfax naive, PP.H3 = 0,999: há eQTL de STX6, mas de outra variante | Extensão |
| E em células estimuladas? | Pelo coloc ABF, sim, em dois estudos (ver a linha abaixo, que corrige isto): Fairfax monócitos LPS 2 h (PP.H4 0,98) e IFNγ 24 h (0,97); Nedelec macrófagos com Listeria (0,87) e Salmonella (0,64). Mais fraco em Alasoo IFNγ e Salmonella (0,20) e Quach LPS 6 h (0,15) | Extensão; o bloco foi definido depois de ver o Open Targets |
| Com vários sinais por traço (§5b)? | Só o Fairfax LPS 2 h se mantém (coloc.susie PP.H4 0,96). Salmonella vira H3 (outra variante); IFNγ tem dois sinais e depende do filtro de pureza (sem resposta); Listeria não tem conjunto credível. **A replicação em dois estudos não se sustenta** | Extensão; corrige a linha acima |
| Em que sentido? | No cérebro, o alelo de risco aumenta STX6 (z de +3,1 a +10,0 no líder do GWAS). Nas células estimuladas, diminui (z de −4,4 a −6,6) | Extensão |

## 2. Dados e métodos

- GWAS GCST90001389 (GRCh37), janela chr1:180,90–181,10 Mb; líder b37 180.961.245 (p = 7,5×10⁻⁹).
- eQTL de STX6 (ENSG00000135823), eQTL Catalogue r8, tabix remoto (`scripts/obter_eqtl_mieloide.py`), no mesmo formato e na mesma janela dos caches de `pipeline/data`. N e rótulos do metadata r8 (commit 7a5b65b). SHA-256 de cada arquivo impresso pelo script.
  - Naive, fixado antes: BLUEPRINT monócito (QTD000021, n 191), Quach monócito (QTD000409, 200), OneK1K CD14 (QTD000609, 560), OneK1K CD16 (QTD000610, 373; sem pares de STX6 na janela), Perez monócito clássico (QTD000603, 165), Alasoo macrófago (QTD000001, 84), Nedelec macrófago (QTD000384, 163), Young micróglia (QTD000559, 104).
  - Estimulado, depois do Open Targets: Fairfax monócito naive, IFNγ 24 h, LPS 2 h e LPS 24 h (QTD000081–084, microarray; sonda ILMN_2157951, a mesma do Open Targets); Quach LPS 6 h (QTD000414); Nedelec Listeria e Salmonella (QTD000379, 389); Alasoo IFNγ e Salmonella (QTD000006, 011).
  - Cérebro: os cinco conjuntos versionados do pipeline principal.
- `scripts/stx6_mieloide_vs_cerebro.py`: harmonização, offset e coloc ABF de `pipeline/lib` (priors padrão p1 = p2 = 10⁻⁴, p12 = 10⁻⁵; sensibilidade p12 = 5×10⁻⁶). z do eQTL no líder do GWAS orientado para o alelo que aumenta o risco.

## 3. Tabela

`resultado.tsv` traz a saída completa. Resumo:

| Conjunto | Estado | PP.H3 | PP.H4 | PP.H4 (p12 5e-6) | z eQTL no líder (alelo de risco) |
|---|---|---|---|---|---|
| CommonMind DLPFC | cérebro | 0,02 | 0,98 | 0,96 | +7,21 |
| ROSMAP DLPFC | cérebro | 0,02 | 0,98 | 0,96 | +10,00 |
| BrainSeq DLPFC | cérebro | 0,02 | 0,98 | 0,96 | +6,54 |
| GTEx DLPFC | cérebro | 0,05 | 0,70 | 0,54 | +3,19 |
| GTEx cerebelo | cérebro | 0,05 | 0,57 | 0,40 | +3,08 |
| 7 conjuntos mieloides naive | repouso | 0,03–0,07 | 0,03–0,14 | ≤ 0,08 | −1,89 a +0,76 |
| Fairfax monócito | repouso | **1,00** | 0,00 | 0,00 | −3,76 |
| Fairfax monócito | LPS 2 h | 0,02 | **0,98** | 0,96 | −5,58 |
| Fairfax monócito | IFNγ 24 h | 0,03 | **0,97** | 0,94 | −6,57 |
| Fairfax monócito | LPS 24 h | 0,03 | 0,11 | 0,06 | −1,71 |
| Nedelec macrófago | Listeria | 0,12 | **0,87** | 0,77 | −4,39 |
| Nedelec macrófago | Salmonella | 0,36 | **0,64** | 0,47 | −5,87 |
| Alasoo macrófago | IFNγ / Salmonella | 0,11 / 0,03 | 0,20 / 0,20 | 0,11 | −2,41 / −2,11 |
| Quach monócito | LPS 6 h | 0,04 | 0,15 | 0,08 | −2,03 |

O Open Targets 26.12 dá o mesmo quadro por outro método (COLOC_PIP_ECAVIAR): H4 de 0,97 em Fairfax LPS 2 h e IFNγ 24 h e em Nedelec Listeria, todos com betaRatioSignAverage −1; não lista nenhum conjunto mieloide naive.

## 4. Interpretação

1. Pelo coloc ABF, parecia um eQTL de resposta: o efeito da variante de risco sobre STX6 em monócitos e macrófagos aparece com estímulo inflamatório e tem sentido oposto ao do cérebro, em dois estudos (Fairfax e Nedelec). A análise com vários sinais (§5b) não sustenta essa replicação: só Fairfax LPS 2 h continua colocalizando (PP.H4 0,96); Nedelec Salmonella passa a H3 (outra variante), Fairfax IFNγ fica sem resposta (dois sinais, depende do filtro de pureza) e Nedelec Listeria não tem conjunto credível. O que resta é um achado de um estudo e uma condição, exploratório.
2. Colocalização não é mediação. O resultado diz que a mesma variante provavelmente move o risco e a expressão de STX6 nesses contextos. Não diz qual contexto importa para a doença.
3. Sentido oposto entre tecidos é comum em eQTL e não indica, por si, dois mecanismos. Também não decide se mais ou menos STX6 aumenta o risco: no cérebro, mais STX6 acompanha o risco; nas células estimuladas, menos.
4. Na busca no PubMed (13/12/2026; STX6 com monócito, macrófago ou micróglia, eQTL e doença priônica ou PSP), o único artigo encontrado foi Jones 2024 (camundongos Stx6 KO). Não encontrei artigo que descreva esse eQTL de resposta no contexto de sCJD, mas a busca não é exaustiva. Küçükali 2025 (Brain) e os GWAS de PSP precisam ser lidos com essa pergunta antes de qualquer alegação de novidade.

## 5. Limitações

- Os três conjuntos do Alasoo vêm das mesmas 84 pessoas, e o Fairfax e o Quach repetem doadores entre condições. Por isso a replicação independente conta por estudo, não por conjunto. Com coloc.susie (§5b), só um estudo (Fairfax) sustenta a colocalização.
- BrainSeq, Quach, Perez e Nedelec têm ancestralidade mista. Neles, a MAF do eQTL discorda da do GWAS em dezenas de variantes, o que indica LD diferente do europeu.

- O bloco estimulado foi definido depois de ver o Open Targets, então não é confirmatório. O bloco naive era pré-definido e deu nulo.
- O coloc ABF supõe uma variante causal; o 1q25 pode ter mais de uma (ver issue #10, coloc.susie).
- **Sensibilidade não declarada antes (23/12/2026).** O ABF supõe desvio-padrão 1 para a expressão. Com o desvio estimado (0,63), o Nedelec Salmonella passa de 0,64 a 0,92. A leitura não muda: com vários sinais por traço ele vira H3 (§5b). Conta em `../onda3_stx6_r8/resultados/pos_plano_sdy.tsv`.
- O Fairfax é microarray de uma sonda; o Nedelec é RNA-seq. Os n são de 163 a 420.
- No Fairfax naive, PP.H3 = 1,00 mostra um eQTL de STX6 de outra variante no repouso, o que precisa de explicação (troca de variante com o estímulo, ou LD).
- O offset b38→b37 constante (−30.864) foi validado para a região de STX6 no pipeline principal.
- Micróglia (n 104) tem pouco poder.

## 5b. Vários sinais por traço (SuSiE-RSS + coloc.susie)

O coloc ABF supõe uma variante causal por traço. `scripts/coloc_susie_estimulados.py` refaz os conjuntos-chave com SuSiE-RSS (L = 10) e coloc.susie (p12 = 5×10⁻⁶), usando a implementação do PR #28 (`pipeline/lib/susie_rss.py`, conferida contra susieR 0.14.2 e coloc 5.2.3) e o LD de 503 europeus do 1000G (variantes com genótipo no painel: 359 a 387 por conjunto). Saída em `resultado_susie.tsv`.

| Conjunto | Conjuntos credíveis do eQTL (líder b37, tamanho) | Contém o líder do GWAS? | coloc.susie PP.H3 / PP.H4 | ABF nas mesmas variantes (p12 = 5×10⁻⁶) | λ LD do eQTL |
|---|---|---|---|---|---|
| CommonMind DLPFC | 180.943.529 (21) | sim | 0,04 / **0,96** | 0,96 | 0,03 |
| ROSMAP DLPFC | 180.950.869 (21) | sim | 0,04 / **0,96** | 0,96 | 0,01 |
| BrainSeq DLPFC | 180.949.780 (19) | sim | 0,04 / **0,96** | 0,96 | 0,13 |
| Fairfax monócito, repouso | 180.994.590 (7) | não | **1,00** / 0,00 | 0,00 | 0,01 |
| Fairfax monócito, LPS 2 h | 180.949.628 (21) | sim | 0,04 / **0,96** | 0,96 | 0,00 |
| Fairfax monócito, IFNγ 24 h | 181.012.797 (14) | não | **0,99** / 0,01 | 0,94 | 0,01 |
| Nedelec macrófago, Listeria | nenhum | — | — | 0,77 | 0,12 |
| Nedelec macrófago, Salmonella | 180.994.590 (2); 181.008.916 (4) | não | **0,95** / 0,00; 0,93 / 0,07 | 0,47 | 0,17 |

O GWAS tem um só conjunto credível (22 variantes, com o líder) em todas as linhas. A coluna ABF usa o mesmo p12 do coloc.susie (5×10⁻⁶), por isso é menor que a do §3 (p12 = 10⁻⁵) e muda só pelo prior; até o commit 05067e0 ela usava 10⁻⁵ sem dizer (0,98, 0,97, 0,87 e 0,64). A conferência cega (§6) achou a diferença.

Leitura:
1. **Só o Fairfax LPS 2 h se mantém.** O conjunto do eQTL contém o líder do GWAS, e o coloc.susie dá 0,96, igual ao cérebro.
2. **Nedelec Salmonella cai e Fairfax IFNγ 24 h fica sem resposta.** No Salmonella, o eQTL principal fica em outra variante (180.994.590, a mesma do Fairfax em repouso, e 181.008.916), e os dois pares viram H3. No IFNγ há dois sinais: o conjunto puro (181.012.797, r = 0,40 com o líder) dá H3 0,99, mas a conferência cega mostrou que o segundo sinal, que envolve o líder, só é descartado pelo filtro de pureza (pureza 0,15); sem o filtro, esse par dá H4 0,77, e num ajuste conjunto as duas variantes têm z condicional de cerca de 4,6 a 4,9. Então o IFNγ não confirma nem refuta. O ABF dava H4 alto porque forçava um sinal só.
3. **Nedelec Listeria não tem conjunto credível** com n = 163 (sem o filtro de pureza, H4 0,68); não dá para dizer nada.
4. Portanto, a "replicação em dois estudos independentes" do §1 **não se sustenta** com vários sinais por traço. O que sobra é um contexto (monócitos com LPS por 2 h, n = 256, microarray) em que a variante de risco colocaliza com menos STX6. Os macrófagos do Nedelec têm λ de 0,12 a 0,17 (ancestralidade mista, LD diferente do painel), o que torna o SuSiE menos confiável ali.

## 5c. Fairfax: análise condicional e efeito por estímulo

`scripts/condicional_fairfax.py` (saída em `resultado_condicional.tsv`) condiciona o eQTL nos sinais que o SuSiE pôs fora do líder do GWAS, com estatísticas resumidas e o LD de 503 europeus do 1000G (fórmula do GCTA-COJO com conjunto fixo; variantes com R²múltiplo > 0,95 com o conjunto saem). Depois refaz o coloc ABF contra o GWAS. Análise pós-hoc, feita depois do §5b.

Controle negativo: condicionar numa variante sem LD com o líder (|r| < 0,05, a de maior |z|) muda o z do líder em no máximo 0,1 e não muda o coloc nos quatro conjuntos do Fairfax. No Nedelec Salmonella o mesmo controle leva o H4 de 0,47 a 0,68, e condicionar nos dois outros sinais inverte o sinal do líder (+5,87 para −4,91) com um máximo de |z| 8,19: o LD do painel não serve para os macrófagos do Nedelec (ancestralidade mista), e esses números não se interpretam.

| Fairfax | Condicionado em | z no líder antes → depois | maior \|z\| depois (r com o líder) | PP.H4 (p12 5×10⁻⁶ / 10⁻⁵) |
|---|---|---|---|---|
| repouso | 180.994.590 | 3,76 → 1,63 | 2,20 (−0,16) | 0,05 / 0,09 |
| LPS 2 h | líder do GWAS | 5,58 → — | 3,37 (0,77) | 0,07 / 0,13 |
| IFNγ 24 h | 181.012.797 | 6,57 → 4,23 | 5,30 em 180.999.351 (0,12) | 0,79 / 0,89 |
| IFNγ 24 h | 181.012.797 + 180.994.590 | 6,57 → 3,18 | 3,51 (0,63) | 0,53 / 0,69 |
| LPS 24 h | — | 1,71 | 2,47 (0,13) | 0,06 / 0,11 |

Efeito do eQTL no líder do GWAS (alelo ALT, beta na escala de cada condição):

| Fairfax | beta (EP), sem condicionar | beta (EP), condicionado no outro sinal |
|---|---|---|
| repouso | 0,184 (0,049) | 0,084 (0,052) |
| LPS 2 h | 0,359 (0,064) | igual (um sinal só) |
| IFNγ 24 h | 0,405 (0,062) | 0,285 (0,067) |
| LPS 24 h | 0,103 (0,060) | igual |

Diferença contra o repouso, z = (b1 − b2)/√(EP1² + EP2²): LPS 2 h +2,16 (p 0,03) sem condicionar e +3,34 (p 0,0008) condicionado; IFNγ +2,80 (p 0,005) e +2,37 (p 0,02); LPS 24 h −1,06 e +0,23. As condições vêm em boa parte dos mesmos doadores; se isso deixa a covariância entre as estimativas positiva, como se espera, esse EP é conservador (ver a sensibilidade a ρ abaixo).

**Teste principal (mudou depois da conferência cega 05).** O teste acima tem dois defeitos que a conferência cega e o revisor dela apontaram: condiciona cada condição num conjunto diferente (assimétrico) e compara betas em escalas diferentes. A Parte C do script corrige os dois: condiciona as quatro condições no mesmo conjunto (180.994.590 + 181.012.797) e divide cada beta por um SD_y estimado (mediana de EP·√(2n·p(1−p)), p do painel, 0,05 < p < 0,95; n 420, 256, 370 e 325). Correção de Benjamini-Hochberg sobre os três contrastes.

| Fairfax | beta padronizado (EP), sem condicionar | condicionamento comum |
|---|---|---|
| repouso | 0,26 (0,07) | 0,08 (0,08) |
| LPS 2 h | 0,47 (0,08) | **0,43 (0,09)** |
| IFNγ 24 h | 0,48 (0,07) | 0,26 (0,08) |
| LPS 24 h | 0,14 (0,08) | 0,11 (0,09) |

**Pós-hoc, não confirmatório.** A [nota de reanálise](nota/NOTA.md) (PR #36) fixou o plano antes de rodar as próprias análises, mas os três contrastes do Fairfax sem condicionar já estavam registrados neste PR (commit 3f3b657), então ela não é um pré-registro no sentido estrito. Ela testa a interação sem condicionar em 8 contrastes de 4 estudos com uma regra fixa de |z| ≥ 3 e conclui "sem evidência suficiente" para todos (LPS 2 h − repouso: z −2,16 orientado pelo alelo de risco; é o mesmo +2,16 daqui, que usa o alelo ALT). Com Bonferroni exato sobre os 8, o IFNγ − repouso daria p 0,040 e o LPS 2 h − repouso, 0,245. O teste abaixo depende de escolhas feitas depois de ver os dados e não substitui aquele.

Com o condicionamento comum, só LPS 2 h − repouso passa: 0,36 SD, z 2,90, p 0,004, p BH 0,011. IFNγ − repouso dá p 0,11 e LPS 24 h, 0,78. Sem condicionar, nenhum contraste passa (p BH ≥ 0,086). O conjunto comum foi escolhido depois de ver os dados. IC 95% dos efeitos padronizados com o condicionamento comum: repouso −0,08 a 0,23; LPS 2 h 0,25 a 0,62; IFNγ 0,10 a 0,42; LPS 24 h −0,06 a 0,29. O contraste direto LPS 2 h − LPS 24 h dá 0,32 SD (IC 95% 0,07 a 0,58; p 0,013, sem correção).

O EP com ρ = 0 só é conservador se a covariância entre as estimativas das duas condições for positiva. Isso é o esperado com os mesmos doadores, mas o sinal de ρ não é observado aqui. Parte C3: com ρ = −0,3, LPS 2 h − repouso ainda dá p BH 0,032; com ρ = 0,3 e 0,6, 0,002 e < 10⁻⁴. A estimativa de ρ do notebook da conferência (variantes nulas de um só locus, tabela 08) não é usada como apoio.

Leitura:
1. **LPS 2 h: o sinal do GWAS é o único detectado.** Condicionado no líder, o maior |z| restante é 3,37 (180.940.588, r 0,77 com o líder; H4 0,07), abaixo do limiar do COJO (p 10⁻⁴), então um 2º sinal fraco não está excluído. Condicionar em 180.940.588 não muda o coloc (H4 0,96 com p12 5×10⁻⁶). Fica coerente com o coloc.susie (0,96).
2. **No repouso, o efeito próprio do líder não é detectado.** O eQTL do repouso é o de 180.994.590; tirado ele, o líder fica com z 1,63. No teste principal (condicionamento comum, beta padronizado) a diferença LPS 2 h − repouso é de 0,36 SD (p BH 0,011); sem condicionar ela não passa. O resultado depende, portanto, de tirar o sinal do repouso com LD de referência. O padrão no tempo (efeito maior com LPS 2 h que com 24 h) é sugestivo: o contraste direto dá p 0,013 sem correção, e o IC do LPS 24 h (−0,06 a 0,29) não exclui um efeito pequeno. É compatível com um eQTL de resposta transitório, mas não o demonstra.
3. **IFNγ 24 h continua sem resposta.** Tirado o sinal puro (181.012.797), o líder mantém z 4,2 e o H4 do ABF fica em 0,79 (era 0,94 sem condicionar; o coloc.susie dava 0,01), mas o maior |z| restante fica numa variante sem LD com o líder (r 0,12), e tirando também o sinal do repouso o H4 cai para 0,53. É compatível com um terceiro componente que o LD de referência não separa. Não muda a conclusão do §5b.
4. Não há afirmação de novidade: o Open Targets 26.12 já mostra a colocalização em monócitos estimulados, e não verificamos se o Fairfax et al. (2014) listam o STX6 entre os eQTL de resposta ao LPS.

Limitações: o condicional usa LD de 1000G EUR, não o da amostra; a padronização por SD_y não corrige diferenças de normalização entre lotes do microarray; no LPS 2 h, a variante 180.940.588 tem z −3,37 condicionada no líder (r² 0,60), um possível 2º sinal fraco; a sonda HT-12 (ILMN_2157951) não contém variante comum em 1000G (checado em nota/e_sonda.py; nota/NOTA.md, seção E), mas variantes raras ou não catalogadas não são excluídas; tudo é pós-hoc, e o conjunto de condicionamento foi escolhido depois de ver os dados.

## 5d. A segunda sonda do microarray (28/12/2026)

O HT-12 mede STX6 com duas sondas. Todas as análises acima do Fairfax usam a ILMN_2157951 e não diziam que havia outra, a ILMN_1777915. O plano
([`nota/PLANO_G.md`](nota/PLANO_G.md)) foi para o git antes do coloc.susie com ela, mas depois de ver o coloc ABF. Resultados em `nota/sonda2/resultados/`.

| Fairfax | z no líder, 1ª / 2ª sonda | PP.H4 na grade, 1ª sonda (sem CS) | PP.H4 na grade, 2ª sonda (sem CS) | Classe, 1ª → 2ª |
|---|---|---|---|---|
| repouso | −3,76 / −3,64 | 0,000 (0/24) | 0,00–0,09 (0/24) | frágil (nula) → frágil (nula) |
| LPS 2 h | −5,58 / −4,27 | 0,82–0,98 (0/24) | 0,73–0,96 (6/24) | **robusta → sem resposta** |
| IFNγ 24 h | −6,57 / −7,42 | 0,002–0,91 (0/24) | 0,82–0,98 (0/24) | **frágil → robusta** |
| LPS 24 h | −1,71 / −2,75 | 0,01–0,10 (12/24) | 0,07–0,43 (12/24) | sem resposta → sem resposta |

- **O que se mantém com as duas:** o alelo de risco vai com menos STX6; em repouso o eQTL é de outra variante; uma condição estimulada colocaliza nas 24 configurações.
- **O que muda:** qual condição é essa. O LPS 2 h com a segunda sonda tem poder 0,45, então a falta de resposta não pesa contra a variante comum.
- **O teste pós-hoc do §5c não se sustenta:** LPS 2 h − repouso dá 0,25 SD, p BH 0,064 (era 0,36 e 0,011). O IFNγ − repouso passa (0,28 SD, p BH 0,041).
- A segunda sonda fica na mesma 3′ UTR, a 215 nt da primeira, sem variante comum. As duas vêm das mesmas pessoas: concordância não é replicação.
- susieR e coloc em R dão o mesmo PP.H4 nas 48 configurações do LPS 2 h e do IFNγ (`nota/sonda2/resultados/confere_R.tsv`).

## 6. Conferência independente

O Arthur rodou o prompt cego no Claude Science (13/12/2026), com liftover pela cadeia hg38ToHg19 da UCSC (pyliftover) em vez do offset. As 1.168 posições mapearam com o mesmo deslocamento de 30.864. Os 21 conjuntos reproduziram PP.H3, PP.H4 (com os dois p12) e o z no líder até a terceira casa decimal. Os pontos novos da conferência estão no §5. A conferência também registrou que `beta` e `odds_ratio` do GWAS discordam de sinal em cerca de 10% das variantes; aqui só se usa `beta`, que é coerente com o EP e o p (ver `research/onda2_prnp`).

O §5b também foi conferido às cegas (13/12/2026, `verificacao/04-stx6-susie-estimulados/`, com susieR e coloc em R). Os conjuntos credíveis, o coloc.susie e o λ bateram em todos os 8 conjuntos até a terceira casa. A conferência achou que a coluna ABF do §5b usava p12 = 10⁻⁵ sem declarar (corrigido para 5×10⁻⁶, agora idêntico), mostrou que o Fairfax IFNγ depende do filtro de pureza (§5b, leitura 2) e registrou que a coluna `effect_allele_frequency` do GWAS é a MAF, não a frequência do alelo de efeito (não é usada aqui).

O §5c foi conferido às cegas (14/12/2026, `verificacao/05-stx6-fairfax-condicional/`, em R, com COJO passo a passo e SuSiE). O coloc condicionado e os betas no líder bateram exatamente. A conferência e o revisor independente dela trouxeram três mudanças: o teste principal passou a ser o de condicionamento comum com beta padronizado (o IFNγ deixa de passar); um controle negativo pareado em LD (r² 0,1 a 0,6 com o líder) e um positivo (condicionar no líder derruba o H4); e o aviso de que um dos conjuntos de condicionamento possíveis do IFNγ (181.012.229 + 181.008.007) apaga o próprio sinal do GWAS e por isso não serve. Ela também confirmou, no artigo do Fairfax (PMID 24604202), que as condições vêm dos mesmos 432 doadores.

## 7. Próximos testes

1. coloc.susie nos conjuntos estimulados, para ver se a variante colocalizada é a mesma do cérebro.
2. Testar a interação do eQTL com o estímulo nos dados do Fairfax (efeito no LPS menos no naive) e conferir se o sentido se mantém.
3. Ler Küçükali 2025 e os GWAS de PSP (o alelo de risco de STX6 é compartilhado) procurando resultados em células imunes.
4. Conferir no Claude Science, às cegas, a tabela do §3. Feito (§6).
5. Fairfax IFNγ 24 h: separar os dois sinais com LD da própria amostra ou com análise condicional, já que o resultado depende do filtro de pureza. Condicional feito (§5c): continua sem resposta; falta LD da própria amostra.
6. Interação genótipo × estímulo com dados individuais do Fairfax (expressão e genótipos; conferir o acesso), que dariam o teste pareado no lugar do EP conservador do §5c.

**Atualização de 23/12/2026:** com o eQTL Catalogue r8 e plano fixado antes, o sentido no LPS precoce replica fora do Fairfax, a colocalização
fica sem resposta e o eQTL do repouso se confirma em RNA-seq ([`../onda3_stx6_r8/`](../onda3_stx6_r8/RELATORIO.md)).

## 8. Reprodução

```bash
cd research/onda2_stx6
python3 -I scripts/obter_eqtl_mieloide.py dados naive
python3 -I scripts/obter_eqtl_mieloide.py dados_estimulados estimulados
python3 -I scripts/stx6_mieloide_vs_cerebro.py dados dados_estimulados > resultado.tsv
python3 -I scripts/coloc_susie_estimulados.py dados dados_estimulados > resultado_susie.tsv   # usa pipeline/lib/susie_rss.py (PR #28)
python3 -I scripts/condicional_fairfax.py dados_estimulados > resultado_condicional.tsv
```

Precisa de `pipeline/data/GCST90001389_buildGRCh37.tsv.gz` (baixado por `pipeline/scripts/obter_gwas.py`), pysam e rede.
