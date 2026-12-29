# Adendos ao plano

O `PLANO.md` não é editado. O que muda ou se esclarece depois do congelamento entra aqui, com data e motivo.

## 28/12/2026, antes de rodar qualquer bloco

Esclarecimentos de implementação; nenhum critério muda.

1. **V3 e os mutantes b e c.** O SuSiE calcula o próprio fator de Bayes, então um erro em `log_abf` ou em W não chega ao coloc.susie. Em V3 o log-fator de Bayes de entrada é sempre o certo.
   V3 não recebe crédito por pegar b ou c. O mutante a chega ao coloc.susie, porque `coloc_susie` usa o mesmo `combinar`.
2. **Mutante e.** Cada variante do QTL troca REF e ALT com probabilidade 107/295, independente das outras. As duas versões recebem a mesma troca.
3. **Erro-padrão zero** numa verificação: reprova se a diferença passar de 10⁻⁹ em módulo.
4. **Mutante que não toca a verificação** (por exemplo d em V1): o resultado é o da versão certa, por construção, e aparece assim na tabela.
5. **Processos.** A máquina tem 4 núcleos, não 2. O resultado não depende disso.

## 28/12/2026, depois de rodar a fase 1

Nenhum critério, semente ou número de repetições mudou. O que se acrescentou depois de ver resultados:

1. **Extra descritivo, fora do plano:** a suíte `tests/` rodada contra cada erro plantado (`scripts/extra_suite.py`, `resultados/extra_suite_atual.tsv`).
2. **Confirmação da menor bateria:** 1 alarme falso em 100. O critério de alarme falso fica como não confirmado; nenhuma bateria extra foi rodada para tentar cumpri-lo.
   O plano diz que verificação com alarme falso acima de 5% não entra na proposta. A taxa observada é 1%; é o IC (até 5,4%) que passa. A bateria entrou na proposta com semente fixa e esta ressalva.
3. **Proposta de testes:** usa sementes próprias (bloco 10) e W próprio no gerador. A primeira versão lia W da biblioteca testada e não pegava o erro c.
4. `scripts/comum.py` passou a se chamar `sim_comum.py`, porque já havia um módulo `comum` em `research/onda2_stx6/nota/`. O conteúdo é o mesmo.
5. `tests/test_reprodutibilidade.py` ganhou a pasta de scripts desta simulação na lista de módulos locais.

## 28/12/2026, revisão dos scripts da fase 1, antes da fase 2

Uma revisão automática da PR apontou falhas nos scripts. As confirmadas foram corrigidas; nenhum resultado, critério ou conclusão mudou.

1. **Retomada.** Uma queda no meio da escrita podia deixar uma tarefa de várias linhas pela metade e tratá-la como pronta. Agora só conta a tarefa inteira. As tabelas publicadas têm todas as linhas (conferido).
2. **Conjuntos do atalho em NumPy.** A conferência comparava a quantidade de conjuntos e se continham a causal, não os conjuntos. Refeita variante a variante: 62 de 62 iguais.
3. **BLAS com 1 thread.** Em quatro scripts o limite entrava depois do NumPy e não valia. Refeitas com 1 thread, a grade do coloc.abf (966 linhas) e a do prior (600) mudam em um valor cada, por 10⁻⁸ e 10⁻¹⁰; nenhuma contagem muda. Ficam as tabelas originais.
4. **Célula incompleta** agora aparece no `resumo.json` e deixa o critério sem julgamento. Não há nenhuma.
5. **Proposta de testes.** V6 usava as mesmas regiões H4 de V3 (8.000 no total). Passou a ter estrato próprio, como na bateria escolhida (9.600). A versão certa passa e os cinco erros reprovam, como antes.
6. Número de repetições diferente do plano só roda em modo de teste (`SIM_FUMACA`).

## 28/12/2026, detalhamento de S3 e S4, antes de rodar a fase 2

O plano deixou o desenho fixado; aqui entram os detalhes. Só o tempo e o número de iterações de alguns ajustes foram vistos, com sementes de teste. Esta seção também é congelada por sha256.

**Comum.** n₂ verdadeiro = 4.000. 650 repetições por célula. H4 e H3 com r² 0,5 ("[0,45; 0,55)"), gerador "Grade". Padrões do repositório: p12 = 5×10⁻⁶ no coloc.susie e 10⁻⁵ no coloc.abf.
Blocos de sementes: 8 (z de S3), 12 (painéis de S3) e 9 (S4).
**Falha de ajuste** = a biblioteca recusa (variância do prior grande demais) ou não converge em 10.000 iterações. A região fica no denominador, sem conjunto credível e sem colocalização, e a taxa de falha é relatada à parte.

**S3. LD de painel**

- Células: (λ₁; λ₂) = (6; 6), (8; 8) e (5,78; 14,43), em H4 e H3: 6 células. O 14,43 só existe no eQTL, por isso vem com a âncora 5,78.
- Cada repetição ajusta os mesmos z com quatro matrizes: a verdadeira e a de painéis com 100, 503 e 2.000 pessoas. Um painel novo por repetição e tamanho, o mesmo para os dois traços. Correlação amostral pura, sem regularização, como no repositório.
- **503 é o tamanho do painel que o repositório usa.** É a linha que responde à pergunta prática.
- Os critérios são julgados em cada célula × traço (12 por matriz). Uma matriz só é "adequada" se as 12 passarem; o número de falhas é sempre dado.
- **Cobertura**, medida de dois jeitos: por região (algum conjunto contém a causal, entre as regiões com conjunto) e por conjunto (fração dos conjuntos que contém a causal). O limite inferior do IC tem de ser ≥ 90% nos dois; o segundo cai quando há conjunto falso.
- **Falso segundo sinal:** ≥ 2 conjuntos no traço. No critério, falha de ajuste conta como evento. Limite superior ≤ 5%: no máximo 21 em 650.
- **PP.H4:** P(> 0,8) e P(> 0,9) no coloc.susie, com diferença pareada contra a matriz verdadeira. Relevante = pelo menos 5 pontos e IC que exclui 0, como no critério 4. O coloc.abf não usa LD e entra como referência.
- Descritivo: tamanho dos conjuntos, e se o diagnóstico de discordância do repositório (`estimar_s_rss`) é maior nas regiões com falso segundo sinal.
- **Expectativa, sem valor de critério:** o painel erra o z esperado em cerca de λ/√n_painel. Com λ = 14,43 isso dá 1,44 (100 pessoas), 0,64 (503) e 0,32 (2.000), então os sinais falsos devem se concentrar no eQTL forte.

**S4. n errado**

- Células: λ (6; 6) e (8; 8), em H4 e H3, com a matriz verdadeira. Extra decidido agora: λ (4; 4), onde o n deveria pesar mais. Não entra no critério, mas é relatado com o mesmo destaque.
- **SuSiE-RSS + coloc.susie**, um n errado por vez: GWAS com 12.618 (efetivo) no lugar de 17.679; eQTL com 2.000 e com 8.000 no lugar de 4.000.
- **coloc.abf com β e EP dados:** o n não entra na função. Não há o que simular; um teste confere a assinatura.
- **coloc.abf com EP reconstruído** (z e frequência certos, V calculada pela fórmula com o n errado): GWAS com n efetivo e φ real (V 1,40 vez maior); GWAS com n total e φ = 0,5 (V 0,71 vez); eQTL com 2.000 e 8.000.
  n efetivo com φ = 0,5 é o uso certo e dá a mesma V por álgebra: é o controle, |Δ PP| ≤ 10⁻⁹.
- Métrica: fração das 650 em que a classe (PP.H4 > 0,8) muda em relação ao n certo, nos mesmos dados. **Relevante se passar de 5%**, como no plano; se o IC contiver 5%, isso é dito. Também: mediana, percentil 95 e máximo de |Δ PP.H4| e o sentido da mudança.

**Conferências.** R (coloc 5.2.3, susieR 0.14.2): 3 primeiras repetições de cada célula, com as 4 matrizes em S3 (72) e com os 4 conjuntos de n em S4 (72). |Δ| ≤ 10⁻⁶ em PP.H3 e PP.H4 e o mesmo número de conjuntos, ou falha nos dois lados.
Atalho em NumPy: 2 primeiras repetições de cada célula e matriz de S3 (48) com a biblioteca sem alteração, pela regra do plano.

| Desfecho | Leitura e ação |
|---|---|
| Painel de 503 passa | No caso otimista, o tamanho do painel sozinho não estraga o SuSiE. Não cobre ancestralidade diferente nem vira evidência a favor de resultado publicado |
| Painel de 503 falha | Dizer em que λ e quanto. Propor, em PR separado, ressalva nos textos que usam SuSiE com esse painel. Nenhum número publicado muda aqui |
| Só o de 100 falha | Limite de tamanho de painel, a relatar |
| A matriz verdadeira falha | O critério não é cumprido nem com o LD certo; relatar e olhar a diferença pareada, não culpar o painel |
| n errado muda a classe em mais de 5% | Dizer qual n e em que λ; propor que o texto declare o n usado |
| n errado não muda | Nesta faixa, o n não é o que decide o PP.H4; relatar com o mesmo destaque |

## 28/12/2026, depois de rodar a fase 2

- Nada mudou no desenho nem nos critérios. As 6 células de S3 e as 6 de S4 têm as 650 repetições. O código dos critérios (`resumo_fase2.py`) foi enviado ao GitHub antes de qualquer resultado ser visto.
- A leitura segue a tabela de desfechos: "painel de 503 passa", "só o de 100 falha" e "n errado não muda".
- **Conferência a mais, feita depois:** a variância do erro de cada painel simulado bate com a teoria, (1 − r²)²/(n − 1), e virou teste.
- **Limite percebido depois:** em S4 o n verdadeiro do eQTL é sempre 4.000, analisado como 2.000 ou 8.000. Não responde pelos eQTL com centenas de pessoas que aparecem em outras análises do repositório.

## 29/12/2026, correções de texto depois da revisão automática

Nenhuma tabela, critério ou conclusão de critério mudou. O que estava escrito errado ou de forma incompleta:

- **"O PP.H4 quase não muda" com painel pequeno.** Só vale para o total de regiões acima de 0,8. Região a região, com 100 pessoas, até 33 de 650 trocam de classe. O relatório, o resumo em inglês e o artigo agora dizem as duas coisas.
- A maior diferença de calibração (0,040) é só das faixas com precisão para julgar; entre todas é 0,061.
- As 252 conferências no R são comparações em 36 regiões, não 252 regiões; as 48 do atalho são em 12.
- S4 dizia "n entre 2.000 e 8.000"; o n verdadeiro foi sempre 4.000.
- O artigo atribuía o intervalo de Clopper-Pearson também às faixas de calibração, que usam o método delta (`PLANO.md`).
- `rodar.sh` e `rodar_fase2.sh` passavam ao R a pasta padrão também no modo de fumaça.

## 29/12/2026, depois da conferência cega e antes de rodar o extra "V8"

A conferência cega (`verificacao/11-simulacao-metodos/`) voltou e concorda com os números. Ela também propõe uma verificação que não estava entre V1–V7 e diz que, sozinha, pega os cinco erros com 500 regiões.
Aqui ela se chama **V8, calibração em desenho equilibrado**. Rodo-a no código real do repositório, com os mutantes de `scripts/mutantes.py`. É um **extra descritivo**, decidido depois de ver a proposta: não muda o critério, a escolha nem o resultado de S1.

- **Regiões:** 160 mil, H0 a H4 sorteadas com 20% cada, efeitos do próprio prior, n₂ = 4.000, sementes novas (bloco 20).
- **Conta:** cada PP é multiplicado por 0,2 / prior declarado e renormalizado. Para cada hipótese, z = soma(indicador − PP) / √soma(PP(1 − PP)). Reprova se algum |z| > 3,09 (α 1%, Bonferroni para cinco).
- **Onde cada erro entra:** (a), (b) e (c) no `coloc.abf`, com p12 declarado 10⁻⁵; (d) no `coloc_susie` com um efeito por traço, p12 declarado 5×10⁻⁶; (e) na cadeia de alelos (`no_painel`) seguida do mesmo `coloc_susie`.
- **Tamanhos:** n ∈ {100, 200, 400, 500, 800, 1.000, 1.600} regiões, em min(400, 160.000/n) baterias sem sobreposição. Sensível e aceitável pelas mesmas regras do plano (limite inferior ≥ 95%; limite superior do alarme falso ≤ 5%, nas duas versões certas). Publico todos os n.

**Resultado, no mesmo dia.** A V8 pega os cinco erros com alarme falso aceitável em 500, 800 e 1.000 regiões. Com 400 não alcança o erro (e); com 1.600 o alarme falso foi 1 em 100 e o limite superior (5,4%) passa de 5%. Tabela: `resultados/extra_v8.tsv`.
No gabarito, a leitura do prompt 4 esperava que (d) fosse o erro mais caro. Na verificação da conferência o mais caro é (e), e aqui também. A expectativa valia só para V1–V7.
