# Onda 2, frente PRNP: o sinal do locus é compatível só com o códon 129; um eQTL cerebelar de PRNP independente do 129 não mostra aumento de risco

**Data:** 13/12/2026 · **Tipo:** análise exploratória (as perguntas surgiram depois de ver o Open Targets; não é confirmatória) · **Base:** `main` em 1081f00 · **Revisão:** um revisor independente reexecutou tudo e achou um erro de escala na imputação; a correção está aplicada e descrita no §6, junto com as da revisão automática do PR (efeito condicional ao 129).

## 0. Resumo

| Pergunta | Resultado | Categoria |
|---|---|---|
| O perfil de z aditivos do GWAS de sCJD na janela do PRNP (1.507 SNPs) se explica só pelo efeito genotípico do códon 129? | Compatível. O modelo sombra, ajustado a dois números publicados (z aditivo do rs1799990 e p = 1,01×10⁻¹³⁵ do modelo heterozigoto), não deixa desvio detectável; acrescentar um segundo SNP livre não melhora o ajuste além do acaso (p empírico 0,78). O poder é limitado pelo ruído do painel de 503 pessoas (DP da sombra ≈ 1,1) | Reanálise |
| O líder aditivo (chr20:4.672.307, rs2093390) ser outro SNP que não o 129 indica segundo sinal? | Não. z = −7,97 contra −7,90 no 129; a diferença cabe no ruído. Os dados não distinguem o modelo sombra do modelo aditivo projetado por LD (SQE 197 contra 190 em 94 SNPs) | Reanálise |
| A colocalização do Open Targets entre o sinal de PRNP e eQTL de PRNP em tecidos periféricos indica mediação por expressão? | Não há como dizer. Em fibroblasto e artéria tibial (GTEx), o eQTL de PRNP é inseparável do 129 (r² 0,67 e 0,94; z condicionais ≤ 2,3). Em cinco coortes cerebrais o 129 não é eQTL de PRNP (z de −1,3 a 2,2) | Reanálise; desfaz a observação O1 do plano |
| A variação genética da expressão de PRNP no cerebelo, independente do 129, muda o risco? | Sem evidência de aumento; a estimativa pontual vai no sentido oposto, sem significância depois de condicionar ao 129. O eQTL forte de PRNP no cerebelo (rs17327121, z = −11,2; r² = 0,003 com o 129) foi imputado no GWAS. Razão de Wald condicional ao 129: OR 0,93 a 0,94 por DP de expressão (±150 kb, λ = 0,1; IC 95% de 0,85 a 1,02; p de 0,07 a 0,11). Sem condicionar: OR 0,92 (0,84 a 1,00), p = 0,04 | Hipótese exploratória; nulo compatível |

## 1. Dados

- GWAS GCST90001389 (Jones et al. 2020; 4.110 casos e 13.569 controles; GRCh37), baixado por `pipeline/scripts/obter_gwas.py`, MD5 conferido (071790d8…). Janela chr20:4,40–4,95 Mb: `dados/gwas_prnp.tsv`.
- Haplótipos faseados do 1000G fase 3, 503 pessoas EUR, 16.710 SNVs bialélicos na mesma janela (`scripts/obter_1000g_prnp.py`; SHA-256 do arquivo gerado 7ebf118f…, não versionado por tamanho).
- eQTL de PRNP (ENSG00000171867), eQTL Catalogue r8, sumstats completas por tabix remoto (`scripts/obter_eqtl_prnp.py`): GTEx (rotulado v10 nos metadados; ver §3.2) fibroblasto (QTD000216), artéria tibial (QTD000141), DLPFC (QTD000176), cerebelo (QTD000166); CommonMind (QTD000075), ROSMAP (QTD000434), BrainSeq (QTD000051). GRCh38; b37 = b38 − 19.353 até b38 4.519.935 e b38 − 19.354 depois, conferido contra o painel (a primeira versão usava −19.354 em toda a janela; ver §6) e em rs1799990 (4.699.605 → 4.680.251) e rs2093390.

## 2. Métodos

**Modelo sombra (`scripts/sombra_129.py`).** O risco depende só do genótipo do códon 129, com riscos relativos r_MM e r_VV contra MV = 1. Para cada SNP, a frequência alélica esperada nos casos é a média das doses no 1000G EUR ponderada por r(genótipo do 129 de cada pessoa); nos controles, a média simples. O z esperado sai do teste alélico com os N do GWAS. Os dois parâmetros são ajustados para reproduzir o z aditivo observado no rs1799990 (−7,90) e o z do modelo heterozigoto (24,8, de p = 1,01×10⁻¹³⁵ em Jones 2020). A incerteza da sombra vem de 200 bootstraps das pessoas do painel. Harmonização por posição e alelos; descartados palindrômicos com MAF > 0,4 e MAF < 0,01.

**eQTL × 129 (`scripts/eqtl_vs_129.py`).** Líder do eQTL em cada conjunto, z no 129, correlação de dose no 1000G EUR e z condicional aproximado z_a|b = (z_a − r z_b)/√(1 − r²).

**Imputação de z (`scripts/impg_alvo.py`).** O rs17327121 não está nos sumstats do GWAS. O z foi imputado por ImpG (Pasaniuc et al. 2014) com LD do 1000G EUR, janelas de ±50 e ±150 kb e λ = 0,1 ou 0,2. O z de teste é z_imp/√(wᵀRw); o efeito na escala verdadeira é z_imp/r²_pred, com EP √(wᵀRw)/r²_pred. Calibração por deixar de fora 40 SNPs observados: correlação 0,995 a 0,996. É otimista: os SNPs deixados de fora têm r²_pred mediano de 0,97 a 0,99, contra 0,71 no alvo, e a conferência no Claude Science estima a incerteza real cerca de 20% maior. Como o 129 (a 85,7 kb do alvo) também tem sinal na janela, z_imp/r²_pred mistura o efeito do alvo com o vazamento do 129 por LD. Por isso o efeito também é estimado condicional ao 129 (`scripts/impg_condicional.py`): GLS de z_g = b·R_g,alvo + a·m_g, em que m_g é a sombra do 129 ou o efeito aditivo do 129 projetado por LD, com S = R_gg + λI e EP sanduíche com R_gg.

**Razão de Wald (`scripts/wald_cerebelo.py`).** β_GWAS = z na escala verdadeira × 0,0262 (mediana do EP do GWAS para MAF ≈ 0,4 na janela). β_eQTL = −0,723 (EP 0,065; alelo T, expressão normalizada do eQTL Catalogue). EP por delta de segunda ordem. Usa-se a coluna `beta` do GWAS, que é coerente com o EP e o p; a coluna `odds_ratio` não é exp(beta) neste arquivo (registro do revisor).

## 3. Resultados

**3.1 Sombra do 129.** Ajuste: r_MM = 2,62 e r_VV = 3,10 (contra MV). Com as frequências do 1000G EUR (MM 45,5%, MV 43,9%, VV 10,5%), isso implica nos casos MM 61%, MV 22% e VV 17%, plausível para a sCJD (a conferir contra uma série publicada). Em 94 SNPs com r² ≥ 0,05 com o 129 ou |z| ≥ 3: correlação observado × sombra 0,893, SQE 197; resíduo máximo 3,2. O modelo aditivo projetado por LD ajusta igual (0,890; SQE 190). Em todos os 1.507 SNPs, o maior resíduo padronizado é 3,8. Os resíduos brutos chegam a 5,7 em 17 SNPs longe do 129 (4,90 a 4,94 Mb, r < 0,07), onde a sombra prevê z ≈ +3 só por ruído do painel: o teste tem poder limitado. Sombra + um SNP livre a ±250 kb (`scripts/segundo_snp.py`, semente 1, 200 simulações): o melhor SNP extra (chr20:4.687.126) reduz a SQE ponderada em 226, contra mediana de 309 sob H0 simulada (p empírico 0,78).

**3.2 eQTL de PRNP.**

| Conjunto | n | Líder do eQTL | z líder | z no 129 | r² líder–129 | z líder \| 129 | z 129 \| líder |
|---|---|---|---|---|---|---|---|
| GTEx fibroblasto | 483 | rs35519959 | 6,83 | 6,73 | 0,67 | 2,30 | 1,98 |
| GTEx artéria tibial | 584 | rs6052771 | 4,89 | 4,59 | 0,94 | 1,76 | −0,55 |
| GTEx DLPFC | 175 | rs1776954* | −2,64 | 0,11 | 0,02 | — | — |
| CommonMind DLPFC | 586 | rs6052790 | 3,75 | 0,86 | 0,02 | — | — |
| ROSMAP DLPFC | 560 | rs2199566* | −2,94 | 1,12 | 0,001 | — | — |
| BrainSeq DLPFC | 479 | rs159795 | −3,68 | 2,20 | 0,002 | — | — |
| GTEx cerebelo | 209 | rs17327121 | −11,18 | −1,27 | 0,003 | −11,27 | −1,87 |

\* Líder entre as variantes que casam com o painel. O líder global é um SNV fora do painel no GTEx DLPFC (rs297761, z −2,73) e uma indel no ROSMAP (rs11482503, z 3,06). Nenhum é eQTL forte, e o z no 129 não muda.

Os n são AN/2 dos próprios arquivos. Para os quatro conjuntos GTEx eles coincidem com os n do GTEx v8 (483, 584, 175, 209), enquanto os metadados r8 do eQTL Catalogue os rotulam GTEx_v10 com n 649, 689, 268 e 263. O pipeline principal usa os n dos metadados (268 e 263) na meta do STX6; a discrepância foi confirmada depois pela granularidade das MAFs: os arquivos do GTEx no FTP ainda são os do release 7, GTEx v8 (`pipeline/reports/relatorio_conferencia_n_qtl_gwas.md`). No GWAS, os líderes do eQTL periférico caem exatamente na sombra do 129 (resíduo padronizado 0,0 e 0,13).

**3.3 Cerebelo.** z do alelo T de rs17327121 imputado no GWAS:

| Janela | λ | r²_pred | z padronizado | OR por DP de expressão (IC 95%) | p |
|---|---|---|---|---|---|
| ±150 kb | 0,1 | 0,71 | 2,10 | 0,92 (0,84 a 1,00) | 0,039 |
| ±150 kb | 0,2 | 0,67 | 1,93 | 0,92 (0,85 a 1,00) | 0,057 |
| ±50 kb | 0,1 | 0,64 | 2,42 | 0,90 (0,82 a 0,98) | 0,018 |
| ±50 kb | 0,2 | 0,61 | 2,36 | 0,90 (0,82 a 0,98) | 0,021 |

Essas linhas supõem que o alvo é o único sinal da janela. Condicional ao 129 (`scripts/impg_condicional.py`; z do alvo na escala verdadeira, EP sanduíche):

| Janela | λ | Modelo do 129 | b (EP) | OR por DP (IC 95%) | p |
|---|---|---|---|---|---|
| ±150 kb | 0,1 | nenhum | 2,41 (1,15) | 0,92 (0,84 a 1,00) | 0,039 |
| ±150 kb | 0,1 | sombra | 2,11 (1,15) | 0,93 (0,85 a 1,01) | 0,070 |
| ±150 kb | 0,1 | aditivo por LD | 1,87 (1,15) | 0,94 (0,86 a 1,02) | 0,107 |
| ±50 kb | 0,1 | sombra | 2,59 (1,22) | 0,91 (0,83 a 0,99) | 0,037 |
| ±50 kb | 0,1 | aditivo por LD | 2,18 (1,23) | 0,92 (0,85 a 1,01) | 0,079 |
| ±250 kb | 0,1 | sombra | 2,03 (1,10) | 0,93 (0,86 a 1,01) | 0,070 |
| ±250 kb | 0,2 | aditivo por LD | 1,63 (1,13) | 0,94 (0,87 a 1,02) | 0,152 |

Em todas as combinações de janela (50, 150 e 250 kb), λ (0,1 e 0,2) e modelo, b fica entre 1,6 e 2,9 e o z entre 1,4 e 2,4. O sentido não muda; a significância nominal depende das escolhas e some em parte delas.

O alelo T reduz a expressão de PRNP no cerebelo e aparece mais nos casos; ou seja, mais expressão acompanha menos risco. O melhor proxy observado (chr20:4.590.095, r = −0,73) tem z −2,12, que no alelo T corresponde a +2,1. O revisor encontrou z padronizado de 1,75 a 2,60 numa grade de janelas (50 a 250 kb) e λ (0,01 a 0,5). A sombra do 129 nesse SNP é 0,98 ± 1,09 (bootstrap): é ruído do painel, e por isso não se desconta.

## 4. Interpretação

1. O sinal aditivo do PRNP no GWAS é compatível só com o 129; o teste tem poder limitado pelo ruído do painel. Se o 129 é o causal, como a literatura assume, colocalização, TWAS ou MR de expressão de PRNP feitos sobre esse sinal violam a exclusão e não devem ser lidos como evidência de dose. Isso desfaz a observação O1 do plano.
2. Este instrumento (um eQTL de PRNP no cerebelo, independente do 129, imputado com LD de 503 pessoas) não mostra aumento de risco com mais expressão. A estimativa pontual vai no sentido oposto (OR de 0,90 a 0,94 por DP), com p de 0,02 a 0,15 conforme janela, λ e o modelo do 129; nada sobrevive à correção pelas escolhas feitas depois de ver os dados. Sob as hipóteses de MR (instrumento válido e sem pleiotropia, o que não foi verificado), o IC torna improvável um aumento de risco grande pela expressão cerebelar captada por este instrumento. Não diz nada sobre expressão em outros tecidos ou outros mecanismos. Não é um nulo demonstrado nem um achado.
3. Isso **não** contradiz a redução de PrP como terapia. A variação é de mRNA, num tecido, em pessoas saudáveis, e de magnitude bem menor que a redução de 50% ou mais que os ensaios buscam. Os modelos animais de dose medem incubação após inoculação, não risco espontâneo.

## 5. Limitações

- Exploratório: a pergunta veio depois de ver o Open Targets.
- LD de referência de 503 pessoas, fora da amostra do GWAS, que mistura coortes europeias de vários países.
- Instrumento único, num tecido, com eQTL ao nível do gene. Pode refletir isoforma ou início de transcrição alternativo (sem checagem de txrevise ou sQTL), e o efeito em outros genes da região (PRND, RASSF2, SLC23A2) não foi checado (pleiotropia). **Atualização de 23/12/2026:** foi checado e **há pleiotropia**; a razão de Wald não pode ser lida como efeito da expressão de PRNP ([`../onda3_prnp_vizinhos/`](../onda3_prnp_vizinhos/RELATORIO.md)).
- O rs17327121 foi imputado; nenhum proxy direto tem r² > 0,53.
- O modelo sombra usa o z heterozigoto de um resumo publicado; não há sumstats estratificados pelo 129.
- mRNA não é proteína; não há pQTL de PrP no cérebro.

## 6. Revisão independente e correções

Um revisor (subagente, sem acesso ao raciocínio desta análise) reexecutou os scripts e conferiu os números. Erros encontrados e corrigidos:

- **Escala do ImpG.** A primeira versão usou o z imputado bruto, encolhido por r²_pred, e EP = 0,0262/√r²_pred. O z de teste passou a ser z_imp/√(wᵀRw), e o efeito, z_imp/r²_pred. O resultado mudou de "OR 0,93 (0,85 a 1,02), sem efeito" para "OR 0,92 (0,84 a 1,00), p = 0,04".
- **"Descontada a sombra".** Retirado: a sombra num SNP independente do 129 é ruído do painel (DP ≈ 1,1).
- **n dos conjuntos GTEx.** Os n vêm agora do campo AN; a divergência com os metadados fica registrada no §3.2.
- **Frases.** "Não precisa de nenhuma variante além do 129" passou a "compatível só com o 129, com poder limitado"; "não mostra efeito" passou a "sem aumento; sinal nominal no sentido oposto".

Conferência independente no Claude Science (prompts cegos, gabarito aberto só depois; 13/12/2026): todos os números dos três prompts reproduziram dentro das tolerâncias. Correções que vieram dela:

- **Deslocamento entre builds.** Não é constante na janela: −19.353 até b38 4.519.935 e −19.354 depois. Com −19.354 em tudo, 361 variantes do BrainSeq abaixo desse ponto não casavam com o painel. O líder do BrainSeq passou de rs1029273 (z 3,18; r² 0,25 com o 129) para rs159795 (z −3,68; r² 0,002), e o do ROSMAP de rs2326510 (z 2,46) para rs2199566 (z −2,94). A conclusão não muda: o 129 não é eQTL de PRNP no cérebro. O líder global agora também é reportado quando fica fora do painel (GTEx DLPFC, ROSMAP).
- **Calibração da imputação otimista.** Registrada no §2.
- **`effect_allele_frequency` trocada em 276 SNPs do GWAS.** (Correção de 23/12/2026: a coluna é a MAF em todo o arquivo; são os SNPs em que o alelo de efeito é o mais comum.) Nada aqui usa essa coluna (frequências vêm do painel); os sinais de beta concordam com os vizinhos em LD.
- **Vazamento do 129 na imputação.** Achado também pelo Claude Science (z padronizado 1,0 a 2,1 tirando o sinal esperado do 129), de acordo com o §3.3.

Revisão automática do PR (CodeRabbit), também incorporada:

- **Sinal do 129 na janela do ImpG.** z_imp/r²_pred só estima o efeito do alvo sem viés se o alvo for o único sinal; o 129 está a 85,7 kb. Condicionar ao 129 (§3.3) baixou o z de 2,1 para 1,6 a 1,8 na análise principal, e o p de 0,04 para 0,07 a 0,11.
- **Teste do segundo SNP.** O código passou a fazer parte do repositório (`scripts/segundo_snp.py`).
- **JSON inválido.** IDs ausentes iam como `NaN`; agora são `null`, com `allow_nan=False`.
- **Escopo da conclusão 2.** Restrito a este instrumento e às hipóteses de MR.

Não houve erro em harmonização, conversão de build, fórmulas do teste alélico, z heterozigoto e z condicional.

## 7. Próximos testes

1. Replicar o eQTL de rs17327121 em outro conjunto de cerebelo (independente de GTEx) e checar sQTL e txQTL.
2. Testar o mesmo instrumento contra o GWAS de duração e idade de início (Hummerich 2024), se os sumstats forem públicos.
3. Repetir com LD de painel maior e conferir a estabilidade do z imputado.
4. Pedir ao grupo de Jones/Mead, com autorização do Arthur, a associação direta de rs17327121 ou de um proxy genotipado.

## 8. Reprodução

```bash
cd research/onda2_prnp
python3 -I scripts/obter_1000g_prnp.py eur_prnp.hap.tsv
python3 -I scripts/sombra_129.py dados/gwas_prnp.tsv eur_prnp.hap.tsv sombra
python3 -I scripts/obter_eqtl_prnp.py QTS000015:QTD000216 QTS000015:QTD000141 QTS000015:QTD000176 \
  QTS000008:QTD000075 QTS000025:QTD000434 QTS000005:QTD000051 QTS000015:QTD000166
python3 -I scripts/eqtl_vs_129.py eur_prnp.hap.tsv sombra_por_snp.tsv QTD0*_prnp.tsv
python3 -I scripts/impg_alvo.py eur_prnp.hap.tsv sombra_por_snp.tsv 4594532 150000 0.1
python3 -I scripts/wald_cerebelo.py 2.409 1.145   # valores da linha anterior
python3 -I scripts/impg_condicional.py eur_prnp.hap.tsv sombra_por_snp.tsv 4594532 150000 0.1
python3 -I scripts/wald_cerebelo.py 2.108 1.147   # alvo + sombra do 129
python3 -I scripts/segundo_snp.py eur_prnp.hap.tsv sombra_por_snp.tsv 1 200
```

Python 3, numpy, pandas, scipy, pysam.
