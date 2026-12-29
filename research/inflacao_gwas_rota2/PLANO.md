# Plano: a inflação do GWAS da sCJD é técnica ou é herdabilidade em SNPs de LD baixo?

Escrito em 29/12/2026, antes de projetar os z da sCJD nas direções de LD (o teste primário) e antes de abrir os GWAS só de casos. O registro é o commit deste arquivo; mudanças vão para `EMENDAS.md`.

## Pergunta

`../teto_herdabilidade/` mostra que o intercepto do LDSC é 1,062 (ep 0,009) e que uma arquitetura com variância por SNP ∝ 1/l também produz isso. O LDSC usa só o χ² de cada SNP, e um SNP sempre marca a si mesmo; por isso o intercepto dele não separa as duas coisas. O repositório conclui que separar exige dados individuais. **Exige mesmo?**

## A ideia

Os z de SNPs vizinhos são correlacionados, e isso foi descartado. Dentro de um bloco de LD com matriz R, para qualquer direção u:

- inflação que multiplica o ruído (estratificação, parentesco, lote difuso): Var(u'z) = **a** · u'Ru, a **mesma** razão em todas as direções;
- genética, **com qualquer distribuição de efeitos**: soma N·Σₖ σₖ²·cov(u'x, xₖ)². Direções de autovalor baixo são contrastes entre SNPs quase iguais, que quase não carregam SNP causal nenhum. O excesso tem de **encolher** ali;
- artefato independente por SNP: soma t·u'u, que **cresce** quando o autovalor cai.

É o princípio do LDER (Song 2022) e do HDL (Ning 2020). O que se acrescenta: a arquitetura fica livre (12 classes de LD × MAF do SNP causal, tipado ou não), em vez de variância igual por SNP.

## O que já foi publicado e o que li

- Jones 2020: texto principal e **métodos do preprint** (medRxiv 2020.04.06.20055376), que o relatório anterior não tinha lido: casos no OmniExpress; controles de vários arrays Illumina "com sobreposição substancial"; A/T e G/C retirados antes da imputação; **14 coortes imputadas em separado** (HRC r1.1) e analisadas juntas; info > 0,9; 10 componentes de MDS; SumHer com painel de 404 finlandeses e K = 0,0002. O apêndice (tabela dos controles, QQ) continua fechado por captcha.
- Hummerich 2024: GWAS de idade de início e de duração **só entre casos**, mesma imputação, λ = 1,000 nos dois. Depositados: GCST90435378 e GCST90435377.
- Lee 2018 e Holmes 2019: o LDSC é imperfeito para medir confundimento. Gazal 2017: h² por SNP é maior em LD baixo, em traços em geral.
- Não achei, em OpenAlex e na web, análise anterior desta inflação. Isso não prova que não exista.

## O que já vi

- Tudo o que está em `../teto_herdabilidade/`.
- No arquivo inteiro (6,3 milhões): λ por MAF (1,035 a 1,070), por N efetivo implícito no erro-padrão (1,095 em 0,85–0,90 do teórico; 1,055 em 0,95–0,98; 1,019 em 0,98–1,00) e em SNPs A/T e C/G (1,054, contra 1,060). **P2 abaixo é, portanto, exploratório.**
- No cromossomo 22, só com painéis de LD e sem GWAS: quanto de cada classe de SNP causal cai em cada faixa de autovalor. Com variância ∝ 1/l, o sinal por direção vai de 0,28 (autovalor 0,3–0,5) a 1,8 (acima de 40). Isso mostra que o teste distingue em princípio. Também mostra que abaixo de 0,3 os painéis discordam entre si em 20% a 30%; essas direções ficam fora.

## Dados

GCST90001389. LD do UK Biobank EUR, HapMap3+ (Zenodo 14614207), para definir as direções. Genótipos de 489 europeus do 1000 Genomas (Zenodo 10515792), para a variância nula e o sinal esperado: amostra independente da que definiu as direções, o que elimina o viés de escolher e medir na mesma matriz. Controles: os dois GWAS só de casos, Crohn (GCST004132), ELA (GCST005647) e Lewy (GCST90001390).

## P1, primário

Blocos LDetect; SNPs do HapMap3+ com MAF ≥ 0,01; fora PRNP, STX6 e GAL3ST1 ± 1 Mb e o MHC. Faixas de autovalor: 0,3; 0,5; 0,8; 1,2; 2; 4; 8; 16; ∞. Em cada faixa, F = Σ(u'z)²/λ ÷ ΣC/λ, C = variância nula no 1000G. **Calibração:** F da sCJD dividido pela média de F nos dois GWAS só de casos (mesmos genótipos de casos, mesma imputação, sem comparação caso-controle). Relatar com e sem calibração.

Modelo: F_b = a + N·Σ_c τ_c·S_bc, τ_c ≥ 0, com a herdabilidade total limitada pelo máximo físico (1 na escala de suscetibilidade, 2,68 na observada com K = 1/7.000). Covariância por jackknife de blocos; IC95% de **a** por perfil.

**Validação, antes do dado real** (simulação com genótipos reais, 100 réplicas por cenário): sem nada; genética uniforme; ∝ 1/l; ∝ l^−1,5; só SNPs de LD < 10; só confundimento; artefato por SNP; metade e metade. O teste só vale se: (i) com genética pura, em qualquer arquitetura, o IC de a excluir 1 em no máximo 10% das réplicas; (ii) com a = 1,062, excluir 1 em pelo menos 80%.

**Regra do veredito.** 0,062 é o excesso a explicar.

| Veredito | Condição |
|---|---|
| técnico | limite inferior de a − 1 acima de 0,031, e a genética além da uniforme não é necessária (p ≥ 0,05) |
| genético | limite superior de a − 1 abaixo de 0,031, e o modelo com a = 1 não é rejeitado |
| ambos | IC de a − 1 exclui 0, e a genética além da uniforme é necessária (p < 0,05) |
| indeterminado | o resto; ou a validação falha; ou o IC de a dos GWAS só de casos (sem calibração) exclui 1 por mais de 0,031 |

"Técnico" quer dizer: não vem da genética do traço. Inclui estratificação, parentesco, lote e imputação; P1 não separa um do outro.

## Secundários

- **P2, qualidade (exploratório).** χ² contra N efetivo implícito, dentro de estratos de LD e MAF. Genética prevê excesso proporcional à informação (inclinação positiva); artefato de imputação ou componente de ancestralidade prevê negativa.
- **P3, de que lado está o desvio.** A frequência no arquivo comparada com a da população (UK Biobank e 1000G). Doença rara: se o efeito é genético, só os casos se afastam da população. Se os **controles** se afastam, é artefato, sem depender de LD. Primeiro confirmar o que é a frequência depositada.
- **P4.** SNPs do OmniExpress contra imputados, e A/T e C/G (sempre imputados aqui), nos mesmos estratos.

P2 a P4 não mudam o veredito de P1; se o contradisserem, o relatório diz isso no mesmo parágrafo.

## O que derrubaria a conclusão "técnico"

F dos GWAS só de casos igualmente alto nas direções baixas (seria erro de LD); Crohn, ELA e Lewy com a mesma assinatura; resultado que dependa de uma faixa, de um cromossomo ou da calibração.
