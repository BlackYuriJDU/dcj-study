# Simulação de métodos — plano fixado antes de simular

Escrito em 28/12/2026, antes de rodar qualquer simulação desta pasta. Congelado por sha256
(`tests/test_simulacao_metodos.py`). Mudança posterior entra como adendo datado em `ADENDOS.md`; este texto não é editado.

Escrito com assistência de IA (Claude, Anthropic), como declarado no README. Não foi revisto por geneticista estatístico.

**Rótulo de tudo que sair daqui: simulação de métodos.** Os dados são 100% sintéticos. O resultado fala do método
(coloc.abf, SuSiE-RSS, coloc.susie) nestas condições. Não diz nada sobre a doença, sobre o STX6 nem sobre se o resultado publicado é verdadeiro.

## Pergunta

Com verdade conhecida, o código que o repositório usa acerta? Quando erra, como?

- **S1 (fase 1).** Uma bateria simulada pega cada erro conhecido, se ele for replantado no código?
- **S2 (fase 1).** Com que frequência coloc.abf e coloc.susie dizem "colocaliza" quando as causais são distintas, e quando são a mesma? As probabilidades são calibradas?
- **S3 (fase 2).** O que muda quando o LD do ajuste vem de um painel finito?
- **S4 (fase 2).** O que muda quando o n informado está errado?

A fase 2 só roda depois do relatório da fase 1 e do ok do autor.

## O que foi olhado antes de congelar

Só entradas e código, nenhuma simulação: tamanho e LD do painel, erros-padrão publicados, tempo de ajuste do SuSiE nos dados reais já versionados.
Resultados prévios conhecidos: `pipeline/reports/relatorio_poder_segundo_sinal_stx6.md` e os relatórios de STX6. Benchmark geral já existe
(Wallace 2021, PLoS Genet, PMC8504726); o que se acrescenta aqui é o caso deste repositório.

## Entradas (todas com fonte)

| Entrada | Valor | Fonte |
|---|---|---|
| LD | 388 variantes × 503 europeus do 1000G; R = correlação das dosagens (posto 145) | `pipeline/data/ld_1000g_eur_stx6.tsv.gz`, sha256 `d4352af2440841dc53f7d25111f2656ef9b4774d3a3d3430083342d370b46bec` |
| GWAS | n = 17.679; 4.110 casos e 13.569 controles; φ = 0,2325; n efetivo 12.618 | n em `pipeline/scripts/coloc_meta_stx6.py` (que não traz a razão); razão em `REVIEW.md`, conferida na API v2 do GWAS Catalog em 28/12/2026 (GCST90001389) |
| eQTL | n = 2.156 (metadata) e 4.000 (implicado pelos erros-padrão) | `pipeline/data/proveniencia_qtl.tsv`; `verificacao/README.md`, pasta 03 |
| Âncora | z esperado 5,78 no GWAS e 14,43 no eQTL | maiores \|z\| de `pipeline/data/stx6_crosscheck_input.tsv`; usados só como tamanho de efeito |
| Alelos trocados | 107 de 295 variantes (36,3%) | `CORRECOES.md`, 23/12/2026 |
| Código | `coloc_abf.py` sha256 `024b8a40…`, `susie_rss.py` sha256 `e4e96b7f…` | `pipeline/lib/`, importado só para leitura |

## Gerador

- z₁ = λ₁·R[·,c₁] + e₁ e z₂ = λ₂·R[·,c₂] + e₂, com e₁, e₂ ~ N(0, R) independentes (sem amostra em comum). c = variante causal; λ = z esperado nela.
- Erro-padrão pela frequência f do painel: EP₁ = 1/√(2f(1−f)·n·φ(1−φ)); EP₂ = 1/√(2f(1−f)·n₂), sdY = 1. β = z·EP.
  Conferência já feita nas entradas: mediana de EP publicado/fórmula = 1,01 no GWAS, 0,99 no eQTL com n = 4.000 e 0,73 com n = 2.156.
- λ positivo sempre: trocar o sinal de todos os z de um traço não muda nenhum dos métodos.
- **Grade** (λ fixo): causais com MAF ≥ 0,05 (286 variantes), porque z = 8 numa variante rara pede efeito implausível. A análise usa sempre as 388.
- **Prior** (λ sorteado): β ~ N(0, W) na causal, W = 0,04 e 0,0225, causais uniformes nas 388. É exatamente o modelo que o coloc.abf supõe.
- H3: r² entre as causais em cinco faixas: "0" = [0; 0,01), "0,2" = [0,15; 0,25), "0,5" = [0,45; 0,55), "0,8" = [0,75; 0,85), "0,95" = [0,93; 0,97).
  c₁ é sorteada entre as variantes com parceira na faixa; c₂, entre as parceiras.
- Semente: `numpy.random.default_rng([bloco, hipótese, índices da célula, repetição])`. O resultado não depende da ordem nem do número de processos. BLAS com 1 thread.

## S2. Calibração

**Bloco A, coloc.abf na grade.** λ₁, λ₂ ∈ {3, 4, 5, 6, 8}, n₂ ∈ {2.156, 4.000}: H0 (2 células), H1 e H2 (10 cada, secundárias), H3 (5 faixas × 25 × 2 = 250) e H4 (50).
2.000 repetições por célula (IC 95% de no máximo ±2,3 pontos). p12 em {10⁻⁵, 5×10⁻⁶, 10⁻⁶} sobre os mesmos dados.

**Bloco B, coloc.susie (L = 10, com o R verdadeiro) e coloc.abf nos mesmos dados.** Configurações (λ₁; λ₂; n₂): (4; 4; 2.156), (6; 6; 2.156), (8; 8; 2.156), (6; 6; 4.000) e âncora (5,78; 14,43; 4.000).
Cada uma com H3 nas 5 faixas e H4, mais uma célula H0 (n₂ = 2.156): 31 células. **650 repetições** por célula: o IC exato de Clopper-Pearson fica em ±3,9 pontos no pior caso
(600 dariam ±4,1). É menos que no bloco A porque cada repetição custa dois ajustes SuSiE.
Regra do repositório: vale o maior PP.H4 entre os pares de conjuntos credíveis; sem conjunto credível em algum traço, não há colocalização.
Para caber no tempo, só o produto matriz-vetor da lib (`_matvec`) roda em NumPy. Conferência: 2 repetições por célula refeitas com a lib sem alteração; |Δ PP| ≤ 10⁻⁶ e os mesmos conjuntos, senão o bloco é refeito sem o atalho.

**Bloco C, calibração sob o próprio prior.** Por n₂: 200 mil regiões H0, 100 mil H1, 100 mil H2, 50 mil H3 e 50 mil H4, com o gerador "Prior",
repesadas pelas probabilidades a priori do coloc para 388 variantes. Curva: PP.H4 médio contra fração realmente H4 em 10 faixas iguais, IC 95% pelo método delta.
Aqui a resposta certa é conhecida por teoria: dado o modelo, o fator de Bayes por variante é exato e o PP.H4 tem de ser calibrado. É o controle positivo do simulador.
As mesmas regiões, repesadas, mostram o que acontece quando o p12 usado não é o verdadeiro (3 × 3).

**Curva secundária, descritiva.** H3 e H4 da grade em partes iguais (faixas de r² com o mesmo peso). Depende da mistura escolhida e não decide nada.

Métricas: P(PP.H4 > 0,8) e P(PP.H4 > 0,9) sob H0 e H3 (falsa colocalização) e sob H4 (poder), PP.H3 e PP.H4 médios, conjuntos credíveis por traço.

### Critérios

1. **Calibrado quanto a falsa colocalização:** em **todas** as células H3 com r² 0, 0,2 e 0,5, o limite superior do IC 95% de P(PP.H4 > 0,9) é ≤ 5%.
   coloc.abf com p12 = 10⁻⁵ (150 células, bloco A); coloc.susie com p12 = 5×10⁻⁶ (15 células, bloco B). Na prática: no máximo 80 eventos em 2.000, ou 21 em 650.
   Se falhar, o relatório diz em quantas e quais células. r² 0,8 e 0,95 não entram no critério, mas são relatados com o mesmo destaque.
2. **Poder adequado** numa célula H4: limite inferior do IC de P(PP.H4 > 0,8) ≥ 80%.
3. **Calibrado sob o prior** (bloco C): em toda faixa com IC de meia-largura ≤ 0,05, |fração observada − PP.H4 médio| ≤ 0,05. Faixa mais imprecisa que isso é "inconclusiva".
4. **Diferença relevante entre coloc.abf e coloc.susie** (mesmos dados, mesmo p12): diferença pareada em P(PP.H4 > 0,8) de pelo menos 5 pontos, com IC 95% que exclui 0.

## S1. Bugs plantados

O código de cada mutante é o arquivo real lido como texto, com **uma** troca feita em memória. Se o trecho não existir exatamente uma vez, o script para. Nada é gravado em `pipeline/`.

| Mutante | Troca | Origem |
|---|---|---|
| a | H4 com p1·p2·p12 | `CORRECOES.md`, G1 |
| b | √r no lugar de √(1−r) | G3 |
| c | W = 0,0016 nos dois traços | G4 |
| d | p12 = 10⁻⁵ no coloc.susie | **não está em `CORRECOES.md`**: é a confusão entre os dois padrões registrada em `verificacao/README.md` (pasta 04) |
| e | variante com alelos trocados é descartada, não invertida | `CORRECOES.md`, 23/12/2026; função `no_painel` |
| v0.4 | a + b + c juntos | estado da v0.4; extra, não entra na seleção |

**Desvio (com a versão certa ao lado).** Mesmos dados nos dois códigos. Células: H0, H3 nas 5 faixas e H4, com (λ₁; λ₂) em (4; 4), (6; 6), (8; 8), n₂ = 4.000, 1.000 repetições.
Relata-se Δ PP.H4 (mediana, percentil 95 de |Δ|, máximo) e a fração com |Δ| > 0,01, a tolerância usada em `verificacao/`.
Para (e), também coloc.susie com L = 10 em H4 e H3 0,8, λ (6; 6) e (8; 8), 150 repetições. Para (d) com L = 10, o bloco B já traz os dois p12.

**Detecção (sem a versão certa).** É a pergunta que importa: em agosto não havia versão certa para comparar. Cada verificação usa só a verdade da simulação e uma identidade teórica. Gerador "Prior", n₂ = 4.000, n regiões por estrato.
π_k é a probabilidade a priori de H_k; m_h(·) é a média nas regiões geradas sob H_h.

| | Verificação | Reprova quando |
|---|---|---|
| V1 | Simetria H0×H1 e H0×H2, coloc.abf: π₀·m₀(PP_k) = π_k·m_k(PP₀) | \|z\| > 3,291 em alguma |
| V2 | Simetria H3×H4, coloc.abf: π₃·m₃(PP₄) = π₄·m₄(PP₃) | \|z\| > 3,090 |
| V3 | A mesma, em `coloc_susie` com os priors padrão da função e π de p12 = 5×10⁻⁶. O "ajuste" é o log-fator de Bayes de um efeito só, sem rodar o SuSiE | \|z\| > 3,090 |
| V4 | Limite sob H0: m₀(PP_k) ≤ 388·p_k, k = 1, 2 | z > 3,090 em alguma |
| V5 | H4 forte (grade, λ = 8 e 8): PP.H4 > 0,5 em pelo menos metade | binomial unilateral p < 0,002 |
| V6 | Cadeia de alelos: 36,3% das variantes do QTL com REF/ALT trocados → `casar_com_gwas` → `no_painel` → coloc.abf. O conjunto credível de 95% de H4 contém a causal em ≥ 95% | binomial unilateral p < 0,002 |
| V7 | Média global, coloc.abf: Σ_h π_h·m_h(PP_k) = π_k, k = 0…4 | \|z\| > 3,540 em alguma |

Cada verificação tem α nominal de 0,002. As médias são assimétricas com n pequeno, então o alarme falso real é medido, não suposto.

n ∈ {25, 50, 100, 200, 400, 800, 1.600} por estrato. Reserva de 160 mil regiões por estrato, cortada em M = min(400, 160.000/n) baterias sem sobreposição.

- **Mutante sensível:** limite inferior do IC 95% da taxa de detecção ≥ 95% (389 de 400, 197 de 200 ou 100 de 100).
- **Versão certa aceitável:** limite superior do IC 95% do alarme falso ≤ 5% (no máximo 11 de 400, 3 de 200 ou 0 de 100).
- **Menor bateria:** entre todos os subconjuntos de V1–V7 (mesmo n em todas), os que tornam a–e sensíveis com alarme falso aceitável; ganha o de menos verificações, depois menor n, depois menos regiões geradas, depois a ordem V1…V7.
- A escolhida é **confirmada** em regiões novas (outro bloco de sementes), com o mesmo M. Os dois resultados são publicados.
- Entrega: proposta de testes nesta pasta, sem entrar em `tests/`.

## Oráculo em R

R 4.5.3, coloc 5.2.3 e susieR 0.14.2 estão disponíveis. As 5 primeiras repetições de cada célula do bloco B (155 regiões) passam pelo `coloc.abf` e pelo `runsusie` + `coloc.susie` reais.
Tolerância: |Δ| ≤ 10⁻⁶ nos PP e o mesmo número de conjuntos credíveis. Toda divergência é listada e explicada, ou declarada sem explicação.
Diferença conhecida: em conjuntos com mais de 100 variantes, o susieR calcula a pureza numa amostra sorteada.

## S3 e S4 (fase 2)

Desenho fixado aqui; um adendo datado, antes de rodar, pode detalhar, não afrouxar.

- **S3.** O repositório só versiona dosagens, não haplótipos. Decisão: painel = n_painel linhas de N(0, R), R_painel = correlação amostral, n_painel ∈ {100, 503, 2.000}, com R verdadeiro como controle.
  Não captura: genótipo discreto, variante rara que some do painel, diferença de ancestralidade entre painel e GWAS, n diferente por variante. É um caso otimista.
  650 repetições; λ 6, 8 e 14,43 com um sinal; coloc em H4 e em H3 r² 0,5. Métricas: cobertura e tamanho do conjunto de 95%, falso segundo sinal (≥ 2 conjuntos), PP.H4.
  Critérios: cobertura adequada se o limite inferior do IC ≥ 90%; falso segundo sinal aceitável se o limite superior ≤ 5%.
- **S4.** (a) n total (17.679) contra efetivo (12.618) no SuSiE-RSS e no coloc; (b) n do eQTL × 0,5, 1 e 2. Mesmos dados, 650 repetições, λ (6; 6) e (8; 8), H4 e H3 r² 0,5.
  Com β e EP dados, o n não entra no coloc.abf; mede-se também o caso em que o EP é reconstruído com o n errado. Relevante se a classe (PP.H4 > 0,8) mudar em mais de 5% das repetições.

## O que cada desfecho significa

| Desfecho | Leitura e ação |
|---|---|
| Critérios 1 e 3 cumpridos | O método se comporta como o modelo promete **neste** LD e com o gerador que ele supõe. É resultado e será relatado como tal. Não vira evidência a favor de nenhuma colocalização publicada |
| Critério 1 falha | Relatar com o mesmo destaque, dizer em que r² e λ. Propor, em PR separado, ressalva nos textos que usam PP.H4 naquela situação. Nenhum número publicado muda nesta branch |
| Critério 3 falha | Há erro no código ou no simulador, porque a teoria garante a calibração. Parar, achar a causa. Se for em `pipeline/lib/`: `ACHADOS_PIPELINE.md` com o caso mínimo |
| Falsa colocalização alta só em r² 0,8 e 0,95 | Limite do método, não bug: relatar a taxa e não chamar de "calibrado" sem essa ressalva |
| Poder baixo | PP.H4 baixo naquela faixa de λ não é evidência de causais distintas; dizer isso |
| Mutante não detectado por nenhuma V | Relatar. Propor teste determinístico (conferir a constante ou a contagem de variantes) |
| Alarme falso acima de 5% | A verificação está mal construída; não entra na proposta |
| coloc.susie e coloc.abf iguais | Também é resultado: com um sinal por traço, o SuSiE não acrescenta nem estraga |

## Escolhas conservadoras já feitas

- O critério 1 vale para a pior célula, não para a média, e usa o limite superior do IC. Com 150 células, uma falha pode ser acaso; ainda assim conta como falha.
- "Sensível" usa o limite inferior do IC, não a estimativa pontual.
- Não há análise intermediária. O número de repetições não muda depois de ver resultado. Célula incompleta é relatada como incompleta.
- A curva "50% H3, 50% H4" não entra em critério, porque a mistura é arbitrária.
- O artigo de métodos fica para depois da fase 2, porque depende de S3 e S4. A verificação cega (`verificacao/11-simulacao-metodos/`) sai na fase 1 com S1 e S2.
- Um teste (`tests/test_metadados_citacao.py`) conta como conferência concluída toda pasta de `verificacao/` que tenha `resultados/`. Uma pasta vazia faria os READMEs anunciarem uma conferência que não ocorreu; o teste passará a contar só pastas com arquivo de resultado.

## O que isto não pode mostrar

Uma região, um LD, z gaussiano, uma causal por traço (dois ou mais sinais por traço não são simulados na fase 1), LD do ajuste igual ao verdadeiro na fase 1, sem ancestralidade, sem amostra em comum, causal sempre entre as variantes analisadas. Todo resultado herda isso.
