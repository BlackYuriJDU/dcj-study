# Guia científico

[English](../en/scientists.md) · **Português** · [Español](../es/cientificos.md) · [← voltar ao README](../../README.pt-BR.md) · outros guias: [desenvolvedores](desenvolvedores.md), [convidados](convidados.md)

Este guia resume o desenho, os métodos e os limites da reanálise. O texto de referência é o manuscrito, [`preprint/manuscrito_preprint.md`](../../preprint/manuscrito_preprint.md) (v0.5, em inglês); cada número abaixo é recalculado por um teste em [`tests/`](../../tests/).

## 1. Pergunta e escopo

As estatísticas-resumo depositadas do maior GWAS de DCJ esporádica, e dois conjuntos de expressão associados, podem ser verificadas de ponta a ponta por alguém de fora do consórcio, com cada etapa inferencial reimplementada e conferida contra uma implementação de referência?

Trata-se de **auditoria e reprodução**, não de estudo de descoberta. A relação entre expressão de STX6 e risco foi estabelecida por Jones et al. (2020) e Küçükali et al. (2025); não há alegação de ineditismo.

## 2. Dados

| Conjunto | Fonte | Desenho | Notas |
|---|---|---|---|
| GWAS GCST90001389 | GWAS Catalog | 4.110 casos / 13.569 controles; 6.314.492 variantes; GRCh37 | Estatísticas-resumo da fase de descoberta; MD5 `071790d80ccae0b41adabc7e0eefbf53` |
| GSE160208 | GEO | 47 amostras de cérebro; painel NanoString de 800 genes | Painel de neuroinflamação por região |
| GSE140069 | GEO | 57 casos, 48 controles; miRNA de sangue total | Idade, sexo e RIN disponíveis como covariáveis |
| eQTL cerebral | eQTL Catalogue release 8 | GTEx (DLPFC, cerebelo; a metadata r8 diz v10, mas os arquivos hoje no FTP são os do release 7, GTEx v8, com 175 e 209 doadores), CommonMind, ROSMAP, BrainSeq; 2.009 amostras | SHA-256 por arquivo em `pipeline/data/proveniencia_qtl.tsv` |
| Referência de LD | 1000 Genomes fase 3: Ensembl REST (painéis ALL e EUR) e VCF fase 3 (503 EUR, GRCh37) | 390 variantes do locus STX6 (388 no painel VCF) | Ensembl REST: agrupar variantes na massa credível por cluster. VCF EUR: matriz de LD do fine-mapping de múltiplos sinais (SuSiE-RSS + `coloc.susie`) |

## 3. Métodos

**QC do GWAS.** Leitura registro a registro (0 registros malformados), normalização de alelos, varredura de significância genômica, λGC global e por faixa de frequência do alelo menor (MAF).

**Descoberta cega de loci.** Varredura do genoma com p < 1e-5 seguida de clumping guloso por distância (±500 kb em torno de cada líder), sem pistas de onde olhar; os loci conhecidos só são conferidos depois. Isso testa a sensibilidade do pipeline em vez de confirmar loci conhecidos de forma circular.

**Fine-mapping (aproximação).** Fatores de Bayes aproximados de Wakefield por variante, com variância do prior W = 0,04 em log(OR); posteriores regionais πᵢ ∝ ABFᵢ. Sem genótipos, reportamos **massa credível por cluster**: a massa posterior no conjunto de variantes com r² ≥ 0,8 em relação ao líder regional, com LD do 1000G ALL e EUR.

**Colocalização.** Modelo do `coloc.abf` (Giambartolomei et al. 2014), reimplementado em [`pipeline/lib/coloc_abf.py`](../../pipeline/lib/coloc_abf.py) e conferido variante a variante contra o `coloc` 5.2.3 do R.

- Priors: p1 = p2 = 1e-4, p12 = 1e-5 (padrão do pacote).
- Priors de efeito: W = 0,2² para o GWAS caso-controle; W = (0,15·sdY)² para o eQTL quantitativo, sdY = 1.
- Harmonização por posição **e** pelos dois alelos; variantes que só casariam na fita complementar são excluídas e contadas. Variantes palindrômicas (A/T, C/G) são mantidas e contadas (59 das 390 casadas), assumindo que as duas fontes usam a fita direta.
- eQTL: metanálise de efeito fixo por inverso da variância entre as cinco coortes, restrita a variantes presentes em pelo menos três conjuntos; 390 variantes casaram com o GWAS pelos dois alelos.

**Análises de expressão.** GSE160208: teste t de Welch por gene no córtex frontal, FDR de Benjamini–Hochberg sobre o conjunto declarado de genes estimáveis. GSE140069: modelo só com grupo versus modelos ajustados por idade, sexo e integridade do RNA (RIN), com checagem de inflação da variância.

## 4. Resultados

| Análise | Resultado |
|---|---|
| Loci | PRNP chr20:4.672.307 (p = 1,62×10⁻¹⁵); GAL3ST1 chr22:30.950.360 (p = 6,18×10⁻¹⁰); STX6 chr1:180.961.245 (p = 7,51×10⁻⁹) |
| Variante índice | rs3747957 recuperada no valor publicado (p = 9,74×10⁻⁹, β = −0,148) |
| Inflação | λGC = 1,0587; amplitude entre estratos de MAF 0,0156 |
| Clumping cego | 3/3 loci conhecidos redescobertos sem pistas |
| Fine-mapping de STX6 | 90,5% da massa regional no cluster líder com r² ≥ 0,8 (ALL e EUR) |
| eQTL de STX6 | Variante líder com p = 7,60×10⁻⁴⁷ na metanálise; 89% de concordância de direção |
| Colocalização | PP.H4 = 0,9796, PP.H3 = 0,0204 (n = 390 variantes) |
| sQTL | Nenhum cis-sQTL significativo para STX6 em nenhuma coorte — um limite do que é detectável, não evidência de ausência |
| GSE160208 | 441 de 742 genes estimáveis com FDR < 0,05 |
| GSE140069 | 89 miRNAs com FDR significativo sem ajuste → 1 após idade, sexo e RIN; só idade: 92 → 4 |

### Sensibilidade de PP.H4 a p12

p12 é o único prior que separa H4 de H3.

| p12 (p1 = p2 = 1e-4) | p12/(p1·p2) | PP.H3 | PP.H4 |
|---|---|---|---|
| 1e-5 (padrão) | 1000 | 0,0204 | 0,9796 |
| 5e-6 | 500 | 0,0400 | 0,9600 |
| 1e-6 | 100 | 0,1723 | 0,8277 |

A região está em LD quase perfeito. Se as 390 variantes fossem intercambiáveis, a razão H4/H3 a priori seria ≈ 2,6; a razão a posteriori é ≈ 48. Parte da separação vem do prior; os dados a ampliam cerca de 19 vezes.

## 5. Interpretação

- **Colocalização não é mediação.** PP.H4 sustenta uma variante causal compartilhada sob um modelo de uma variante causal. Não coloca a expressão de STX6 no caminho causal.
- **O gene-alvo não fica decidido por esta análise.** Na Open Targets Platform (release de dados 26.12), o mesmo conjunto credível do GWAS também colocaliza com eQTLs cerebrais do gene vizinho KIAA1614 (H4 ≈ 0,97), e os escores locus-to-gene favorecem STX6 (0,47) sobre KIAA1614 (0,15). Compartilhar a variante com a expressão de um gene não exclui outro. Com o mesmo pipeline, os mesmos conjuntos e os mesmos priors de STX6, o meta-eQTL de KIAA1614 aponta para outra variante (H3 = 0,9997, H4 = 4×10⁻⁶); só o GTEx v10 DLPFC sozinho dá H4 = 0,81. Admitindo vários sinais por traço (SuSiE-RSS + `coloc.susie`, LD de referência 1000G EUR; `relatorio_coloc_susie_stx6.md`), o eQTL de KIAA1614 tem quatro conjuntos credíveis e nenhum colocaliza com o GWAS (maior H4 = 0,0101 com p12 = 5×10⁻⁶, o padrão do `coloc.susie`; 0,0200 com p12 = 10⁻⁵), enquanto STX6 mantém um sinal por traço e H4 = 0,96 (0,98 com p12 = 10⁻⁵). Os dados apontam STX6, não KIAA1614; o LD de referência pode criar ou esconder sinais, e a pergunta só se fecha com LD da própria amostra.
- A queda de 89 para 1 no GSE140069 indica que o sinal sem ajuste é em grande parte confundido pela idade; não mede uma proporção do efeito atribuível à idade.

## 6. A correção v0.4 → v0.5

A v0.4 reportava H3 ≈ 0,995 (sem colocalização). Duas cópias da mesma combinação errada multiplicavam o termo de H4 por p1·p2·p12 em vez de p12 (um fator de 10⁻⁸ com os priors padrão); o ABF também usava √r em vez de √(1−r), e o prior de efeito estava descrito de forma errada. Corrigido, o resultado é PP.H4 = 0,98. Os valores de antes e depois de cada número afetado estão em [`CORRECOES.md`](../../CORRECOES.md); a conferência com o R está em [`pipeline/reports/relatorio_validacao_coloc_R.md`](../../pipeline/reports/relatorio_validacao_coloc_R.md).

## 7. Limitações

- Só estatísticas-resumo. O fine-mapping de múltiplos sinais (SuSiE-RSS) usa LD de referência (503 europeus do 1000G), não da amostra do GWAS; a discordância entre z e LD pode criar ou esconder sinais (λ = 0,004 no GWAS, 0,095 na meta-eQTL de STX6). Achar um único sinal no GWAS não exclui um 2º sinal fraco: em simulação (ruído em torno de um z marginal esperado de 3, 4, 5 e 6; as contagens não são condicionais ao z observado), o SuSiE-RSS acha o 2º sinal ao lado do da líder em 25, 63, 112 e 141 de 200 vezes (`relatorio_poder_segundo_sinal_stx6.md`; uma conferência cega em R deu 37, 67, 111 e 149).
- O `coloc.abf` supõe no máximo uma variante causal por traço; o `coloc.susie` (issue #10) relaxa isso e dá H4 = 0,96 para STX6, mas depende do LD de referência.
- Sem as 59 variantes palindrômicas, o PP.H4 fica em 0,981 (0,836 com p12 = 10⁻⁶): o resultado não depende delas (`relatorio_coloc_meta_stx6.md`).
- Os dois tecidos do GTEx compartilham doadores. A grade discreta avaliada inclui independência, ρ estimado = 0,26, 0,50, 0,90, 0,97 e o teste de estresse 0,99, além das análises com um só tecido. Nos pontos até 0,97 efetivamente testados, o PP.H4 fica em 0,979 ou mais; com um só tecido, fica entre 0,9795 e 0,9796; em ρ = 0,99, cai para 0,5973. A grade não permite inferir resultados para todos os valores intermediários nem estabelecer um limiar contínuo entre 0,97 e 0,99. A estimativa de ρ = 0,26 vem de um subconjunto de variantes nulas selecionado pelos próprios z e pode estar enviesada; trate-a como cenário de sensibilidade, não como medida definitiva da correlação real (`relatorio_coloc_meta_stx6.md`).
- Tecido adulto em bulk (DLPFC, cerebelo) aproxima, mas não é, o tecido afetado na DCJ.
- GWAS de ancestralidade europeia. O GWAS chinês de DCJ esporádica de 2026 (143 casos, 301 controles; Alzheimer's & Dementia, doi:10.1002/alz.71999) é muito menor e relatou só loci sugestivos, então uma replicação entre ancestralidades ainda não tem poder adequado: para os efeitos europeus do STX6 e do GAL3ST1 o poder é de 0,15 a 0,22 (teste bilateral, α = 0,05, com frequências supostas, porque as do Leste Asiático não estão disponíveis), e o artigo reporta p = 0,58 nos dois (`relatorio_gwas_chines.md`).
- Autor único; sem revisão por pares.

## 8. Pontos abertos de revisão

Acompanhados na [issue #5](https://github.com/BlackYuriJDU/dcj-study/issues/5): escolha dos priors, sobreposição de doadores na metanálise, o deslocamento constante GRCh38→GRCh37 (−30.864 pb, validado em `relatorio_validacao_offset_genomico.md`), `coloc.susie`, redação e um job opcional de CI com o `coloc` 5.2.3 do R. Comentários de geneticistas estatísticos são bem-vindos como issues.

## Referências principais

1. Jones E, Hummerich H, Viré E, et al. Identification of novel risk loci and causal insights for sporadic Creutzfeldt–Jakob disease. *Lancet Neurol* 2020. doi:10.1016/S1474-4422(20)30273-8
2. Küçükali F, Hill E, Watzeels T, et al. Multiomic analyses direct hypotheses for Creutzfeldt–Jakob disease risk genes. *Brain* 2025. doi:10.1093/brain/awaf032
3. Giambartolomei C, Vukcevic D, Schadt EE, et al. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. *PLoS Genet* 2014. doi:10.1371/journal.pgen.1004383
4. Wakefield J. Bayes factors for genome-wide association studies: comparison with P-values. *Genet Epidemiol* 2009.

A lista completa está no manuscrito.
