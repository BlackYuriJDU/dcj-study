# Onda 2, E4b: o risco de sCJD em STX6 colocaliza com eQTL de STX6 em monócitos e macrófagos estimulados, com sentido oposto ao do cérebro

**Data:** 13/12/2026 · **Tipo:** análise exploratória. O bloco naive foi fixado antes de ver resultados; o bloco estimulado foi acrescentado depois de ver no Open Targets 26.12 que as colocalizações mieloides de STX6 eram só em células estimuladas. · **Base:** `main` em 6bc3e5c.

## 1. Resultado

| Pergunta | Resposta | Natureza |
|---|---|---|
| O sinal de sCJD em STX6 colocaliza com eQTL de STX6 em células mieloides em repouso? | Não. PP.H4 de 0,03 a 0,14 em 7 conjuntos naive (monócitos, macrófagos, micróglia). No Fairfax naive, PP.H3 = 0,999: há eQTL de STX6, mas de outra variante | Extensão |
| E em células estimuladas? | Sim, em dois estudos independentes: Fairfax monócitos LPS 2 h (PP.H4 0,98) e IFNγ 24 h (0,97); Nedelec macrófagos com Listeria (0,87) e Salmonella (0,64). Mais fraco em Alasoo IFNγ e Salmonella (0,20) e Quach LPS 6 h (0,15) | Extensão; o bloco foi definido depois de ver o Open Targets |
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

1. Este é um eQTL de resposta: o efeito da variante de risco sobre STX6 em monócitos e macrófagos aparece com estímulo inflamatório e tem sentido oposto ao do cérebro. Isso se repete em dois estudos independentes (Fairfax e Nedelec), com estímulos diferentes.
2. Colocalização não é mediação. O resultado diz que a mesma variante provavelmente move o risco e a expressão de STX6 nesses contextos. Não diz qual contexto importa para a doença.
3. Sentido oposto entre tecidos é comum em eQTL e não indica, por si, dois mecanismos. Também não decide se mais ou menos STX6 aumenta o risco: no cérebro, mais STX6 acompanha o risco; nas células estimuladas, menos.
4. Na busca no PubMed (13/12/2026; STX6 com monócito, macrófago ou micróglia, eQTL e doença priônica ou PSP), o único artigo encontrado foi Jones 2024 (camundongos Stx6 KO). Não encontrei artigo que descreva esse eQTL de resposta no contexto de sCJD, mas a busca não é exaustiva. Küçükali 2025 (Brain) e os GWAS de PSP precisam ser lidos com essa pergunta antes de qualquer alegação de novidade.

## 5. Limitações

- Os três conjuntos do Alasoo vêm das mesmas 84 pessoas, e o Fairfax e o Quach repetem doadores entre condições. Por isso a replicação independente conta por estudo (Fairfax e Nedelec), não por conjunto.
- BrainSeq, Quach, Perez e Nedelec têm ancestralidade mista. Neles, a MAF do eQTL discorda da do GWAS em dezenas de variantes, o que indica LD diferente do europeu.

- O bloco estimulado foi definido depois de ver o Open Targets, então não é confirmatório. O bloco naive era pré-definido e deu nulo.
- O coloc ABF supõe uma variante causal; o 1q25 pode ter mais de uma (ver issue #10, coloc.susie).
- O Fairfax é microarray de uma sonda; o Nedelec é RNA-seq. Os n são de 163 a 420.
- No Fairfax naive, PP.H3 = 1,00 mostra um eQTL de STX6 de outra variante no repouso, o que precisa de explicação (troca de variante com o estímulo, ou LD).
- O offset b38→b37 constante (−30.864) foi validado para a região de STX6 no pipeline principal.
- Micróglia (n 104) tem pouco poder.

## 6. Conferência independente

O Arthur rodou o prompt cego no Claude Science (13/12/2026), com liftover pela cadeia hg38ToHg19 da UCSC (pyliftover) em vez do offset. As 1.168 posições mapearam com o mesmo deslocamento de 30.864. Os 21 conjuntos reproduziram PP.H3, PP.H4 (com os dois p12) e o z no líder até a terceira casa decimal. Os pontos novos da conferência estão no §5. A conferência também registrou que `beta` e `odds_ratio` do GWAS discordam de sinal em cerca de 10% das variantes; aqui só se usa `beta`, que é coerente com o EP e o p (ver `research/onda2_prnp`).

## 7. Próximos testes

1. coloc.susie nos conjuntos estimulados, para ver se a variante colocalizada é a mesma do cérebro.
2. Testar a interação do eQTL com o estímulo nos dados do Fairfax (efeito no LPS menos no naive) e conferir se o sentido se mantém.
3. Ler Küçükali 2025 e os GWAS de PSP (o alelo de risco de STX6 é compartilhado) procurando resultados em células imunes.
4. Conferir no Claude Science, às cegas, a tabela do §3.

## 8. Reprodução

```bash
cd research/onda2_stx6
python3 -I scripts/obter_eqtl_mieloide.py dados naive
python3 -I scripts/obter_eqtl_mieloide.py dados_estimulados estimulados
python3 -I scripts/stx6_mieloide_vs_cerebro.py dados dados_estimulados > resultado.tsv
```

Precisa de `pipeline/data/GCST90001389_buildGRCh37.tsv.gz` (baixado por `pipeline/scripts/obter_gwas.py`), pysam e rede.
