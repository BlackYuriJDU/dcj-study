# Conferência dos n dos eQTL e da consistência interna do GWAS

Gerado em 2026-12-23 por `pipeline/scripts/confere_n_qtl_e_gwas.py`.
Nenhum dos dois achados muda o PP.H4 principal do STX6; ambos mudam o que se pode afirmar sobre os dados de entrada.

## 1. Quantos indivíduos geraram cada cache de eQTL

A MAF publicada pelo eQTL Catalogue é calculada nos indivíduos do próprio conjunto, então é k/(2n) com k inteiro. *Ajuste* = fração das MAFs que são múltiplos de 1/(2n). O n inferido é o menor n com ajuste máximo (se n serve, 2n também serve).

| Gene | Conjunto | n (metadata r8) | ajuste com esse n | n inferido | ajuste | MAFs |
|---|---|---|---|---|---|---|
| STX6 | CommonMind DLPFC (QTD000075) | 586 | 1.000 | 586 | 1.000 | 887 |
| STX6 | ROSMAP DLPFC (QTD000434) | 560 | 1.000 | 560 | 1.000 | 711 |
| STX6 | BrainSeq DLPFC (QTD000051) | 479 | 1.000 | 479 | 1.000 | 1167 |
| STX6 | GTEx_v10 DLPFC (QTD000176) | 268 | 0.000 | 175 **≠** | 0.993 | 582 |
| STX6 | GTEx_v10 cerebelo (QTD000166) | 263 | 0.002 | 209 **≠** | 0.987 | 606 |
| KIAA1614 | CommonMind DLPFC (QTD000075) | 586 | 1.000 | 586 | 1.000 | 887 |
| KIAA1614 | ROSMAP DLPFC (QTD000434) | 560 | 1.000 | 560 | 1.000 | 711 |
| KIAA1614 | BrainSeq DLPFC (QTD000051) | 479 | 1.000 | 479 | 1.000 | 1167 |
| KIAA1614 | GTEx_v10 DLPFC (QTD000176) | 268 | 0.000 | 175 **≠** | 0.993 | 582 |
| KIAA1614 | GTEx_v10 cerebelo (QTD000166) | 263 | 0.002 | 209 **≠** | 0.987 | 606 |

Os três conjuntos fora do GTEx servem de controle positivo: o n da metadata é exatamente o n inferido. Nos dois GTEx, o n inferido é o tamanho amostral do **GTEx v8** (córtex frontal BA9 = 175; cerebelo = 209; estimativas pela granularidade, que coincidem com os n publicados do GTEx v8), embora a metadata r8 rotule os conjuntos como GTEx_v10 com 268 e 263. O erro é nosso, não do eQTL Catalogue: o r8 reprocessa o GTEx v10 mantendo os mesmos IDs de conjunto do v8, e, segundo os mantenedores (issue #58 de eQTL-Catalogue/eQTL-Catalogue-resources), a metadata r8 já é pública mas as sumstats r8 do GTEx ainda não estavam no FTP. Os arquivos que baixamos com esses IDs são, portanto, os do release 7 (GTEx v8), e o n certo para eles é o da metadata r7.

### Efeito na meta do STX6

| | n da metadata | n inferido |
|---|---|---|
| Soma dos n | 2.156 | 2.009 |
| PP.H4 principal (sdY = 1) | 0.9796 | 0.9796 |
| Variantes | 390 | 390 |
| sdY estimado, GTEx_v10 DLPFC | 0.81 | 0.65 |
| sdY estimado, GTEx_v10 cerebelo | 1.00 | 0.89 |
| ρ máximo do cenário GLS (doadores em comum) | 0.991 | 0.915 |
| PP.H4 nesse cenário (padrão / p12 = 10⁻⁶) | 0.5973 / 0.1292 | 0.9794 / 0.8265 |

O PP.H4 principal é idêntico porque o fator de Bayes usa β, EP e sdY = 1, sem n. O n entra em dois diagnósticos: o sdY estimado (fica mais perto de 0,6–0,9, compatível com expressão normalizada) e o ρ máximo do cenário de doadores em comum, √(n_menor/n_maior). Com os n estimados esse cenário extremo deixa de derrubar o PP.H4. O relatório da meta continua usando o n da metadata, que dá o pior caso; a melhor estimativa do número de amostras é a segunda coluna.

## 2. Consistência interna do arquivo do GWAS

Linhas: 6.314.492 · malformadas ou com OR/IC/EP ≤ 0: 0.

### β/EP × odds_ratio/IC95% × p_value

- sinal(β) ≠ sinal(log OR) em **1.193.436** variantes (18.9%), mas em 0 das 213 com p < 10⁻⁵.
- Numa amostra fixa (1 a cada 100 linhas; 63.145 variantes), o |z| de β/EP reproduz o p_value (mediana |Δz| = 2.6e-06); o |z| de log(OR)/EP(IC) não (mediana |Δz| = 0.38).
- Medianas: EP / EP(IC) = 1.02; |β| / |log OR| = 0.87.

Leitura: β, EP e p vêm de um mesmo modelo; OR e IC vêm de outro (provavelmente de outra etapa ou ajuste da meta-análise original). Nos sinais fortes as duas rotas concordam em direção. O pipeline usa só β e EP, então nenhuma análise do repositório é afetada; quem usar OR/IC deste arquivo deve saber que eles não reproduzem o p_value.

### effect_allele_frequency é a MAF

No arquivo inteiro, 0 das 6.314.492 variantes têm valor acima de 0,5: a coluna traz a frequência do alelo menos comum, não a do alelo de efeito. Até 23/12/2026 este relatório chamava isso de "EAF trocada" em parte das variantes. Conferência com o 1000 Genomes EUR na janela do STX6:

Variantes do GWAS na janela: 411; casadas com o painel (503 EUR, GRCh37) pelos dois alelos: 388.

| Valor comparado à frequência do alelo de efeito no painel | variantes | sinal de z coerente com o LD do líder | incoerente |
|---|---|---|---|
| bate | 272 | 41 | 0 |
| bate com a do OUTRO alelo | 47 | 23 | 0 |
| ambígua (alelo de efeito com frequência 0,4–0,6 no painel) | 69 | 43 | 0 |
| não bate com nenhum | 0 | 0 | 0 |

Exemplos em que o alelo de efeito é o mais comum: 180.961.121 G>A: coluna 0.303, painel 0.679; 180.957.130 C>A: coluna 0.303, painel 0.679; 180.956.195 T>C: coluna 0.303, painel 0.679.

Teste de sinal: para variantes com |r| ≥ 0,3 com o líder (chr1:180.961.245, z = -5.78) e |z| ≥ 2, o sinal de z × z_líder deve ser o sinal de r (r calculado com as dosagens do alelo de efeito). Nenhuma variante testada é incoerente, inclusive as 23 de alelo de efeito comum que passam no filtro (das 47; as demais não são testadas). O teste é relativo ao líder: inverter todos os β não o mudaria, então ele não prova a orientação absoluta; mostra só que as variantes testadas têm sinal coerente com o líder. Como a coluna é a MAF, os λ por faixa de MAF não são afetados, e a colocalização usa só β e EP. No locus PRNP o mesmo acontece em 276 variantes (achado da conferência cega 01).

## O que fazer com isso

- Citar a meta cerebral do STX6 como 2.009 amostras estimadas pela MAF dos arquivos (2.156 pela metadata r8).
- Não usar OR/IC nem EAF deste GWAS para orientar alelos ou calcular z; usar β e EP.
- Quando as sumstats r8 (GTEx v10) do GTEx forem publicadas, baixar de novo e refazer a meta: os SHA-256 da proveniência denunciam a troca.
- Avisar os mantenedores do GWAS Catalog (a coluna de EAF traz a MAF; OR/IC inconsistentes com p) — só com aprovação do Arthur, que envia.
