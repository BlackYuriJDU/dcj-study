# 04 · Fairfax: sinais independentes, coloc condicional e efeito por estímulo (pacote 05)

Os dados são idênticos byte a byte aos dos pacotes 01 e 04. São 388 variantes no painel de 503 EUR; cada conjunto de eQTL casa entre 359 e 373 delas. A aplicação de cada framework está explicada no fim deste arquivo.

## 1–2. Quantos sinais e qual é o do GWAS
Usei dois métodos, análise condicional passo a passo (COJO-like) e SuSiE-RSS, e comparei todos os modelos possíveis de 1 e 2 sinais (tabelas 02 e 03).

| Condição | Sinais | Sinal do GWAS? |
|---|---|---|
| Repouso (n 420) | 1: 180994590 (r² = 0,10 com o líder) | **Não**. Condicionado nele, o z no líder cai de 3,76 para 1,63 |
| LPS 2 h (256) | 1: 180949628 (r² = 0,996) e um possível 2º fraco (180940588, p ≈ 7e-4) | **Sim** |
| IFNγ 24 h (370) | ≥ 2; o principal é 181012229/181012797 (r² = 0,16), que **não** é o do GWAS. O COJO é instável (z conjunto de até ±13) | **Não resolvido** |
| LPS 24 h (325) | nenhum detectado | — |
| Nedelec Salmonella (167) | 2–3, mas o LD não é válido (ancestralidade mista) | Não interpretável |

## 3. coloc.abf condicional (tabelas 04, 05 e 14)

| Condição | H4 sem condicionar | Condicionado nos sinais que não são do GWAS | H4 (p12 5e-6 / 1e-5) |
|---|---|---|---|
| Repouso | 0,00 (H3 1,00) | 180994590 | 0,05 / 0,09; o H1 domina (o sinal do líder não é detectado) |
| LPS 2 h | 0,96 | nenhum (sensibilidade: 180994590 → 0,95) | 0,96 / 0,98 |
| IFNγ 24 h | 0,94 | 181012797 | **0,79 / 0,89**, mas cai para 0,37–0,53 com outros conjuntos de condicionamento |
| LPS 24 h | 0,06 | nenhum | 0,06 / 0,11 |

Controles:
- **Negativo (aleatório):** condicionar em 2 variantes nulas sorteadas 200 vezes deixa o z no líder e o H4 inalterados (IC 90% estreito).
- **Negativo (pareado em LD):** condicionar em variantes com r² de 0,1 a 0,6 com o líder muda pouco o z no líder (por exemplo, no LPS 2 h a mediana passa de 5,58 para 5,33).
- **Positivo:** condicionar no próprio líder derruba o H4 (LPS 2 h: 0,96 → 0,07; IFNγ: → 0,30).
- **Conjunto de condicionamento que invalida o resultado:** 181012229 + 181008007 no IFNγ também apaga o sinal do GWAS (z do GWAS no líder: −5,78 → 0,23). Ou seja, esse conjunto removeria o próprio sinal do GWAS, e por isso foi descartado.

## 4. Efeito no líder por condição (alelo A, protetor; tabelas 10 e 11, análise principal)

A análise principal usa beta padronizado por condição, condicionamento comum {180994590, 181012797} e ρ = 0.

| Condição | beta (SD) ± se |
|---|---|
| repouso | 0,08 ± 0,08 |
| LPS 2 h | **0,44 ± 0,10** |
| IFNγ 24 h | 0,26 ± 0,08 |
| LPS 24 h | 0,11 ± 0,09 |

- **LPS 2 h − repouso:** diferença de 0,36 SD (z = 2,90; p = 0,0037; p BH = 0,011). É o único contraste que sobrevive.
- **IFNγ − repouso:** 0,18 (p = 0,11).
- **LPS 24 h − repouso:** 0,03 (p = 0,78).
- **Sem condicionar:** nenhum contraste passa no BH (p BH ≥ 0,086).
- **Robustez:** o resultado é o mesmo com dois proxies do líder (r² ≥ 0,99) e com ridge de 0,05 (tabela 09).

Pressupostos do teste:
1. Os betas das condições são comparáveis na escala padronizada. A padronização é aproximada e não corrige diferenças de normalização entre lotes de microarray.
2. ρ = 0: como as condições vêm dos mesmos doadores, a sobreposição é positiva e o teste é **conservador**.
3. Normalidade assintótica.
4. O condicionamento com LD de referência é aproximado.

## 5. Interpretação
- **O efeito no líder depende do estímulo?** Há indício de que sim para o **LPS 2 h**: o efeito é maior que no repouso, com o alelo de risco G ↓ STX6 em monócitos estimulados, no sentido oposto ao do cérebro. Esse resultado depende de remover o sinal 180994590 do repouso e de escolhas feitas depois de ver os dados.
- **O IFNγ 24 h colocaliza?** O resultado é **inconclusivo**. Existe um sinal compatível com o do GWAS (H4 de 0,79–0,89 depois de condicionar em 181012797), mas ele não sobrevive a todos os conjuntos de condicionamento razoáveis, e o modelo de sinais é instável.
- **O que estes dados permitem afirmar:** que há sinais distintos no locus e que o sinal do GWAS aparece no LPS 2 h.
- **O que não permitem afirmar:**
  - qual é a variante causal;
  - se as diferenças entre estímulos são biológicas ou efeito de escala/normalização do microarray;
  - interação genótipo × estímulo, que exige os dados individuais pareados;
  - conclusões para não europeus.

## Evidência externa (RAG, verificada na web)
- **Fairfax 2014 (Science; PMID 24604202):** monócitos CD14 de 432 europeus, Illumina HT-12, com 414 indivíduos sem estímulo, 367 com IFNγ, 322 com LPS 24 h e 261 com LPS 2 h. Isso confirma que os doadores se sobrepõem entre as condições.
- **Jones 2020 (Lancet Neurol; PMID 32949544):** os alelos de risco em STX6 aumentam a expressão no cérebro. Isso é consistente com as análises 01–03.

## Problemas nos dados e no método
- A coluna `effect_allele_frequency` do GWAS é a MAF.
- Os betas do eQTL não estão em SD comum entre as condições.
- O COJO com LD de referência fica instável no IFNγ.
- O Nedelec tem LD inválido para o painel EUR.
- Não há sequência da sonda HT-12 para checar SNP na sonda.
- Os conjuntos de condicionamento foram escolhidos depois de ver os dados.
- O ρ estimado no próprio locus não é confiável.

## Frameworks aplicados
- **PS/DECOMP/Least-to-Most:** `00_plano.md`, escrito antes de computar.
- **PECO/FINER:** formulação da pergunta.
- **ToT:** hipóteses H_a–H_d.
- **PAL/PoT/TIR:** todo o cálculo foi feito em código (R: susieR, coloc).
- **SC:** COJO × SuSiE × comparação exaustiva de modelos (MCTS/LATS adaptado: busca em todos os pares).
- **CoVe:** perguntas de verificação na tabela 09 (proxies do líder, ridge) e na tabela 14.
- **CRITIC/RARR/RAG/IRCoT:** busca na web do desenho do Fairfax e do achado de Jones 2020.
- **MAD/Red Team:** um agente independente revisou as tabelas; veja `REVISAO_RED_TEAM.md`.
- **SRF:** a seção 4 foi refeita depois da revisão.
- **CI/BH:** IC e correção de Benjamini-Hochberg.
- **QC/V&V:** tabela 01, controles positivo e negativo.
- **HARKing:** declarado como risco.
- **FAIR/SOP:** código e dados intermediários organizados neste pacote.
- **Não aplicados por não serem pertinentes:** PRISMA/AMSTAR/GRADE/ROBIS (não é revisão sistemática), CONSORT/TRIPOD (não há ensaio nem modelo preditivo), MR/TWAS/GSEA (fora do escopo do prompt) e MCMC.
