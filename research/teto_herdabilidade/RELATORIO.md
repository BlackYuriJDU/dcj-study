# Quanto SNPs comuns podem prever a sCJD, e de onde vem a herdabilidade publicada

28/12/2026. Rótulo: a herdabilidade é **reprodução**; o intercepto, a escala e o teto são **extensão**. O plano ([`PLANO.md`](PLANO.md)) foi enviado antes do cálculo. A pergunta do intercepto é **posterior aos dados**; as regras dos testes dela foram fixadas antes de rodá-los ([`EMENDAS.md`](EMENDAS.md)). Sem conferência cega nem revisão humana.

## Resposta curta

1. **A herdabilidade publicada depende de supor zero confundimento.** Jones 2020 relata h²SNP = 0,26. O arquivo público devolve 0,260 quando o intercepto é forçado a 1. Com o intercepto livre, sobra h² = 0,041 (ep 0,040), que não se distingue de zero, e o intercepto é 1,062 (ep 0,009).
2. **Os dados públicos não dizem o que é essa inflação.** Pode ser confundimento técnico, ou herdabilidade concentrada de forma extrema em SNPs de LD baixo. Gradiente geográfico não é.
3. **O 0,26 está na escala observada**, com 23% de casos na amostra. Na escala de suscetibilidade, com risco de vida de 1 em 7.000, ele vale 0,097. Se 0,26 já fosse suscetibilidade, o χ² médio seria 1,25, e não 1,08.
4. **Nem a genética comum perfeita viabiliza recrutar por genótipo.** Na estimativa mais favorável do plano, o ensaio de prevenção no 1% de maior risco ainda pede 195 mil participantes, tirados de 19 milhões de pessoas genotipadas.
5. **Os três loci conhecidos resistem.** Corrigidos pelo intercepto, PRNP, GAL3ST1 e STX6 continuam abaixo de 5×10⁻⁸.

## 1. Herdabilidade (`resultados/h2.json`)

GCST90001389, 1.032.457 SNPs do HapMap3, χ² médio 1,078, λGC 1,059 no arquivo inteiro (o artigo relata 1,026; não sei explicar a diferença).

| Estimador | Intercepto | h² observada (ep) |
|---|---|---|
| E1, LDSC, 1000G EUR (primário) | 1,062 (0,009), livre | 0,041 (0,040) |
| E3, LDSC, Pan-UKBB EUR | 1,064 (0,008), livre | 0,027 (0,029) |
| E2, LDSC, 1000G EUR | 1, fixo | 0,222 (0,022) |
| E4, modelo LDAK-Thin | 1, fixo | 0,260 (0,025) |
| Publicado: LDAK / GCTA (Jones 2020) | não informado no texto principal | 0,26 (0,014) / 0,24 (0,023) |

Em E1, 80% do excesso de χ² fica no intercepto. Tirar o PRNP, os três loci ou o MHC, subir a MAF para 5%, baixar o corte de χ² ou mudar o número de blocos deixa h² entre 0,038 e 0,052. O modelo LDAK com intercepto livre dá 0,047 (ep 0,037), então a diferença vem do intercepto, e não do modelo.

![χ² médio por faixa de LD score](resultados/figura1.png)

**Figura 1.** Se a inflação fosse herdabilidade espalhada pelos SNPs comuns, o χ² cresceria a partir de 1 com o LD score. Ele já começa inflado: 1,090 na faixa de LD mais baixo.

Hummerich 2024 cita 0,18 a 0,26 para o mesmo GWAS "usando métodos diferentes". Jones 2020 calculou com SumHer e GCTA, e concluiu do λ de 1,026 que não precisava de correção.

## 2. Tentativas de derrubar

| Teste | Resultado |
|---|---|
| Meu código contra o pacote `ldsc` 2.0.1 | mesmos h², erro-padrão e intercepto, diferença abaixo de 10⁻⁹ (`resultados/oficial.json`) |
| χ² embaralhados, 20 vezes | h² médio −0,0002 |
| Controles positivos (T4) | Crohn z 11,8; ELA z 4,2; Lewy z 2,3 (sem o MHC). O fluxo passa na regra (z ≥ 3 em dois de três) |
| Parte da inflação no intercepto | Crohn 26%, ELA 28%, Lewy −2%, **sCJD 80%** |
| Gradiente geográfico (T1) | **negativo**: \|z\| ≤ 0,15 em sul−norte, FIN−norte e TSI−IBS (`resultados/t1.json`) |
| Tamanho efetivo pelos erros-padrão | 3.041 contra 3.156 teórico: perda de 4%, corrigida no teto |
| Escala, com casos sorteados a K = 1/7.000 | h² recuperada: 0,0205, 0,0488 e 0,1001 para 0,02, 0,05 e 0,10; o RR log-normal erra 5% a 10% **para cima** (`resultados/valida_escala.json`) |

**Simulação com LD real (T2, T3, T6; `resultados/simulacao.tsv`).** Quantas réplicas sem confundimento chegam ao observado (h² ≤ 0,0415 e intercepto ≥ 1,0617)?

| Herdabilidade verdadeira | LD | Réplicas extremas |
|---|---|---|
| 0,26 em todos os SNPs, em 1% ou em 0,1% | EUR, sul ou FIN | 0 em 1.200 |
| 0,26 em LD baixo | EUR ou sul | 0 em 300 |
| 0,26 em LD baixo | FIN | **44 em 100** |
| ajustada para dar o E2 observado, variância ∝ l^−0,75 | EUR | 3 em 200 |
| idem, variância ∝ 1/l (h² = 0,37) | EUR | **94 em 200** |

As duas linhas em negrito impedem dizer "incompatível com ausência de confundimento". A regra do T2 foi cumprida, mas ela fixava h² em 0,26, o que favorecia a minha leitura; por isso o T6. A linha FIN usa só 99 pessoas, e o ruído dessa LD infla o intercepto por si (1,023 com herdabilidade espalhada).

Para a explicação genética valer, a sCJD teria de ser muito diferente das outras três doenças: a razão entre h² com intercepto livre e fixo é 0,19 na sCJD, contra 0,69 em Crohn, 0,71 na ELA e 1,02 em Lewy. Na simulação ela é 0,92 com herdabilidade espalhada e 0,14 com variância ∝ 1/l.

**Hipótese, não resultado.** Todos os casos foram genotipados num array Illumina OmniExpress e os controles vieram de bases públicas. SNPs de LD baixo são os mais difíceis de imputar, e é neles que a inflação é maior. Efeito de lote ou de imputação explicaria o padrão. Quem tem os dados individuais pode testar: GWAS entre conjuntos de controles, e intercepto por qualidade de imputação.

## 3. Consequência nos loci (`resultados/t5.json`)

| Locus | p no arquivo | p com χ²/1,062 |
|---|---|---|
| PRNP | 1,6×10⁻¹⁵ | 1,1×10⁻¹⁴ |
| GAL3ST1 | 6,2×10⁻¹⁰ | 1,9×10⁻⁹ |
| STX6 | 7,5×10⁻⁹ | 2,0×10⁻⁸ |
| chr16, sugestivo | 5,7×10⁻⁸ | 1,4×10⁻⁷ |

Jones 2020 também replicou os três em casos independentes. As variantes com p < 10⁻⁵ caem de 213 para 141, o que pesa em buscas que usam sinais fracos.

## 4. O teto (`resultados/teto.json`)

O escore perfeito tem variância σ² = h²obs / [P(1−P)] em log do risco, conta que não usa o risco de vida, e multiplica o genótipo do códon 129. O ensaio é o de [`../teto_prevencao/`](../teto_prevencao/RELATORIO.md): 65 anos ou mais, 5 anos, HR 0,5.

| Genética comum conhecida sem erro | h²obs | AUC | RR no 1% do topo | Participantes |
|---|---|---|---|---|
| Hoje: 129 + *STX6* + *GAL3ST1* (relatório anterior) | | 0,63 | 2,1 | 1,7 milhão |
| E1, central | 0,041 | 0,69 | 4,2 | 825 mil |
| E1, limite superior de 95% | 0,119 | 0,75 | 8,0 | 435 mil |
| E4, central (perto do publicado) | 0,258 | 0,82 | 15,2 | 229 mil |
| E4, limite superior de 95% (o mais favorável do plano) | 0,308 | 0,84 | 17,8 | **195 mil** |
| Estresse posterior: tudo em LD baixo, limite superior | 0,444 | | 25,5 | 137 mil |

**Regra D2: "inviável mesmo com genética perfeita"**, porque até o caso mais favorável passa de 100 mil. Para o veredito virar, h²obs teria de ser 0,61. O corte de 100 mil é meu; quem achar 200 mil viável lê a tabela de outro modo. Recrutar no 0,1% do topo baixa o ensaio para 77 mil no caso mais favorável, mas exige genotipar 77 milhões de pessoas com 65 anos ou mais.

**O que muda em relação ao relatório anterior.** O "cerca de 2 vezes" vale para os loci conhecidos. O teto dos SNPs comuns é bem maior, de 4 a 18 vezes. A conclusão sobre o ensaio se mantém, agora sem a ressalva dos loci por descobrir.

**E alcançar o teto?** Com controles ilimitados e 60 mil segmentos independentes, capturar metade de σ² pede 40 mil casos se h² for a publicada (20 a 67 mil, conforme o número de segmentos) e 87 mil no limite superior de E1. O GWAS usado aqui tem 4.110.

## Limitações

1. Só sumário público. A causa da inflação não é identificável aqui.
2. O LDSC subestima: na simulação com herdabilidade espalhada devolve 0,22 para 0,26, e o IC95% cobre só 70%. O limite superior de E1 (0,119) é, portanto, baixo demais; o veredito não depende dele.
3. Só europeus, SNPs comuns e efeitos aditivos, mais o códon 129. Variantes raras e interações ficam fora: é o teto de SNPs comuns, não da genética.
4. O estimador LDAK foi escrito aqui, com os taggings publicados; o programa original não foi rodado. A coincidência com 0,26 é a única conferência dele.
5. Li o texto principal de Jones 2020, não o apêndice, que pode informar escala e intercepto.
6. O ensaio herda as aproximações de incidência de `../teto_prevencao/`. O escore perfeito supõe risco proporcional constante depois dos 65 anos.
7. A comparação com três doenças é descritiva; elas diferem em tamanho, desenho e arquitetura.

## Próximo teste de maior valor

Pedir a quem tem os genótipos o intercepto do LDSC num GWAS só de controles, por array. É o que separa as duas explicações.

## Refazer

Sem baixar nada (o que `tests/test_teto_herdabilidade.py` confere):

```
cd research/teto_herdabilidade
python -I scripts/teto.py resultados/h2.json ../onda2_prnp/dados/sombra_resumo.json resultados/teto.json
python -I scripts/resume_simulacao.py resultados/h2.json dados/replicas.json.gz resultados/simulacao.tsv
python -I scripts/figura.py - resultados/h2.json dados/faixas_ld.tsv resultados/figura1.png
```

Da fonte: `scripts/prepara.py`, `estima.py`, `confere_oficial.py`, `painel.py`, `t1_gradiente.py`, `simula.py`, `controles.py`, `t5_loci.py` e `valida_escala.py`, nesta ordem; o uso está no topo de cada um. Entradas com SHA-256 em `dados/sha256_entradas.txt`. `dados/blocos.json` guarda as somas por bloco que bastam para refazer h², erro-padrão e intercepto sem o GWAS.
