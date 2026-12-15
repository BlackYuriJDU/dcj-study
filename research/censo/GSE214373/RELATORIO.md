# Relatório — GSE214373 (Censo PR 2, validação cruzada da assinatura congelada)

Plano: [`planos/GSE214373.md`](../planos/GSE214373.md), sha256 `c843ceeecba4d6f2a71663d57cb1509a9f026add6700185d22ae577eb5d5fd16` (confere com `PLANO.md`; conferido por teste e pelo script antes de ler qualquer dado). Assinatura: [`GSE124571/resultados/assinatura_congelada.tsv`](../GSE124571/resultados/assinatura_congelada.tsv), sha256 `bb76a1918c78a80ecf5d9c7b7c19ffdec6cbc0841a426aae3e6d718fb5105104` (conferido pelo script antes de ler qualquer dado; também confere o caminho do plano, `assinatura_trafego_vesicular.tsv`). A assinatura não foi reselecionada, filtrada nem ajustada. Data da análise: 2026-12-15.

**Rótulo: `extensao`, validação externa conforme o plano** (outra coorte, outro banco de tecidos, outra plataforma) de uma assinatura derivada em GSE124571. A regra de validação do plano **não foi atendida** (ver Desfecho primário). Este relatório não afirma que a assinatura se replica.

Reprodução: `.venv/bin/python -I research/censo/GSE214373/scripts/analise.py`, depois `.venv/bin/python -I research/censo/GSE214373/scripts/atlas.py`. Teste: `tests/test_censo_GSE214373.py`. Números em `resultados/resultados.json`; escore por doador em `resultados/escores_por_doador.tsv`; mapeamento gene a gene em `resultados/genes_mapeados.tsv`.

## Resumo

| Resultado | Rótulo | Estimativa (sCJD − controle, escore em z) | IC 95% | p / q | Leitura |
|---|---|---|---|---|---|
| **Primário: escore da assinatura (110 genes)** | `extensao` | +0,857 (d = 1,44) | [−0,044; 1,759] | p = 0,0589 (Welch); p = 0,0195 (permutação exata) | **Não detectado** pelo critério do plano (IC inclui 0); MDE = 1,703 DP |
| Sub-escore endossomo (família BH) | `extensao` | +1,049 | [0,076; 2,021] | q = 0,0748 | Não detectado após BH |
| Sub-escore lisossomo (família BH) | `extensao` | +0,835 | [−0,111; 1,781] | q = 0,0748 | Não detectado |
| Sub-escore exossomo extracelular (família BH) | `extensao` | +0,814 | [−0,046; 1,673] | q = 0,0748 | Não detectado |

**Teto de evidência:** com 5 × 9 doadores, o MDE é 1,703 DP (1,014 em unidades de escore). O d observado (1,44) fica abaixo dele. O teste de equivalência do plano (Δ = 0,8 DP) **não passou**: o TOST dá p = 0,829 (TOST de Welch, margens ±0,8 × DP combinado; o plano não fixa a variante). Com este n, ele também tem pouco poder, porque o MDE (1,703 DP) é maior que Δ; o plano já dizia que "com 5 × 9 o TOST praticamente não passa". A leitura é **"não detectado; MDE ≈ 1,7 DP"**, nunca "nulo forte" nem "não replica".

## Desenho e unidade

- 14 amostras no GEO (GPL18573, Illumina NextSeq 500; RNA-seq total com depleção de rRNA, PE75): `condition: sCJD` 5 (GSM6604800–04), `condition: control` 9 (GSM6604805–13). Confere com o desenho declarado no plano (5 / 9). Segunda rota: o MINiML traz as mesmas 14 amostras e as mesmas três características (`condition`, `Sex`, `tissue`).
- **Unidade = doador, n = 14 (5 sCJD, 9 controles).** Uma biblioteca por doador; nenhuma réplica técnica declarada. Os 14 títulos têm IDs de doador distintos. A maior correlação entre dois doadores (log2(CPM + 1), 4.303 genes com CPM ≥ 1 em todos) é 0,987 (67097 × 67106), com mediana de 0,911. Nada indica uma amostra duplicada.
- Tecido: `Brain, Frontal Cortex` nos 14 (giro frontal superior, segundo o protocolo). A região é constante.
- Sexo (GEO): sCJD 1 M / 4 F; controles 5 M / 4 F. O sexo inferido por expressão (XIST × média de 7 genes do Y) **concorda** com o declarado nas 14 amostras.
- Idade, intervalo post-mortem (PMI), RIN e lote **não** existem por amostra nesta série. A primeira versão deste relatório dizia "não existem por amostra no GEO", o que estava errado: o GEO publica idade e PMI por doador no manifesto da subsérie irmã GSE214374. Por decisão do mantenedor (2026-12-15), esse arquivo fica fora deste PR e entra no PR do GSE214374. Idade e PMI não são usados aqui (ver Emenda 1, revertida). O texto da série diz que as bibliotecas foram sequenciadas "em dois pools de 7", sem dizer quais amostras foram em cada pool.
- Atlas: [`ATLAS.tsv`](ATLAS.tsv) (schema de `ATLAS_METADADOS.tsv`). Dados e sha256: [`dados/MANIFESTO.tsv`](dados/MANIFESTO.tsv). Todos os arquivos têm ≤ 10 MB e estão versionados.

## Mapeamento da assinatura

A regra foi fixada em [`MAPEAMENTO.md`](MAPEAMENTO.md) e commitada (`eb47d34`) antes de qualquer escore.

- A assinatura tem 111 genes (94 up, 17 down). **Usados: 110 (93 up, 17 down).**
- **1 ausente**, excluído sem substituto: `FLJ20489` (up, lisossomo). O símbolo não existe no NCBI Gene atual, nem como sinônimo único.
- 10 genes localizados por sinônimo único, por terem símbolo antigo na plataforma de GSE124571. É o mesmo gene, não um substituto: C5orf32, D4S234E, GPR56, HIST1H2BD, M6PRBP1, PGCP, PHB, RAB7L1, SLC9A3R1, VIL2.
- Nenhum gene com variância zero.
- Por termo, entre os usados: endossomo 14 (9 up, 5 down); lisossomo 20 (17 up, 3 down); exossomo extracelular 90 (79 up, 11 down).

## Desfecho primário

Escore = média dos z dos genes up − média dos z dos genes down. O z vem do log2(CPM + 1) das contagens brutas, por gene, sobre os 14 doadores. A direção é a congelada no PR 1.

- Δ = +0,857; IC 95% [−0,044; 1,759]; t = 2,311; gl = 6,19; p = 0,0589 (Welch bilateral).
- p de permutação exata (C(14,5) = 2.002 rearranjos, diferença de médias) = 0,0195. A estatística da permutação (diferença de médias) **não** foi fixada no plano nem no `MAPEAMENTO.md`; foi escolhida na implementação. Com \|t de Welch\| como estatística, a mesma permutação dá p = 0,0370 (calculado na revisão; só descritivo).
- d = 1,44 (DP combinado = 0,595).
- **MDE** (poder 80%, α = 0,05, 5 × 9, `TTestIndPower`) = **1,703 DP**, como previsto no plano (≈ 1,70).
- Regra de decisão do plano: validação exige escore maior em sCJD **e** IC 95% de Welch excluindo 0. **Não atendida.** O sinal é o previsto, mas o IC inclui 0.
- A permutação é reportada ao lado, como o plano manda, mas não é a regra de decisão. A diferença entre os p é compatível com a heterogeneidade de variância (não testada): o gl de Welch cai para 6,19, e o escore varia mais entre os sCJD (de −0,215 a 1,716) do que entre os controles. Os dois p não são combinados, e nenhum deles é escolhido depois de visto.
- Escores por doador: sCJD 53846 1,716; 56720 0,750; 54580 0,338; 54466 0,166; 56093 −0,215. Controles: de −1,127 a 0,467.

## Família pré-declarada (BH em 3 testes)

| Sub-assinatura | Genes (up/down) | Δ | IC 95% | p | q (BH) |
|---|---|---|---|---|---|
| endossomo | 14 (9/5) | +1,049 | [0,076; 2,021] | 0,0381 | 0,0748 |
| lisossomo | 20 (17/3) | +0,835 | [−0,111; 1,781] | 0,0748 | 0,0748 |
| exossomo extracelular | 90 (79/11) | +0,814 | [−0,046; 1,673] | 0,0598 | 0,0748 |

Nenhuma sub-assinatura passa de q < 0,05. O IC não corrigido do endossomo exclui 0, mas sem correção isso não é lido como detecção. Os genes se sobrepõem entre os termos, então os três testes não são independentes. As três ficam em "não detectado; MDE = 1,703 DP".

## Sensibilidades (as 3 do plano)

1. **Só genes up** (a direção dominante publicada; rótulo `descritivo`, sensibilidade): Δ = **−0,608**; IC 95% [−2,360; 1,143]; p = 0,3946; MDE = 1,703 DP. A estimativa pontual tem sinal oposto ao previsto, mas o IC inclui 0: o componente up não é detectado em nenhum sentido. Como o escore primário é a diferença dos dois componentes, a média dos z dos 17 genes down fica 1,466 menor em sCJD. O sinal positivo do primário vem, portanto, do componente down. Essa média é puxada pelo doador 56093 (componente up = −2,870), a amostra de baixa complexidade do D1-2; nos demais sCJD o componente up vai de −0,118 a 0,685, e nos controles de −0,352 a 0,461 (`resultados.json` → `componentes_por_doador`, descritivo). Isso é aritmética do próprio escore, não um teste novo.
2. **Média ponderada pelo inverso da variância nos controles** (`descritivo`, sensibilidade): Δ = +0,601; IC 95% [−0,076; 1,278]; p = 0,0739; d = 1,24; MDE = 1,703 DP.
3. **Ajuste por covariáveis** (`descritivo`, sensibilidade): a série traz sexo; idade e PMI não existem nesta série (existem no manifesto de GSE214374, fora do escopo deste PR; Emenda 1 revertida); a região é constante. Pelo MQO escore ~ grupo + sexo, o coeficiente do grupo é +0,791, com IC 95% [−0,012; 1,594] e p = 0,0529. O MDE do coeficiente, com os 14 doadores e gl = 11, é 1,829 DP residual (t não central; esse valor depende só do desenho). Em unidades de escore, com o DP residual estimado do modelo (0,614), dá 1,123. Idade, PMI, RIN e lote ficam sem ajuste.

Nenhuma sensibilidade muda a leitura do primário.

## QC (descritivo)

- **Vínculo das amostras:** a ordem das colunas do CSV (numérica) **não** é a ordem dos GSM. O vínculo é feito pelo prefixo do `Sample_title`, nunca pela posição (`MAPEAMENTO.md`).
- **Matriz normalizada do depositante (DESeq2):** o mesmo escore calculado em log2(normalizada + 1) correlaciona r = 0,949 com o primário, mas dá d = 2,00, contra 1,44. O tamanho do efeito depende da normalização. O primário segue a normalização fixada no plano. Este número não é um teste e não substitui o primário.
- **Complexidade das bibliotecas (achado D1-2 em [`ACHADOS.md`](ACHADOS.md)):** as bibliotecas sCJD detectam menos genes, com mediana de 34.201 contra 42.489 nos controles. A amostra 56093 tem 62% das contagens em 3 loci e uma razão contagem bruta / DESeq2 de 0,052, contra 0,54–2,35 nas demais. A 53846 tem a menor correlação mediana com os demais doadores (0,647). A qualidade e a composição da biblioteca estão em parte alinhadas com o grupo.

## O que reproduz

- O desenho declarado no plano (5 sCJD / 9 controles, doadores distintos) e o sexo declarado no GEO, que confere com a expressão de XIST e dos genes do Y.

**Observado, mas não é critério de validação:** o sinal do escore primário (sCJD > controle) e o das três sub-assinaturas. Esse sinal vem do componente down (17 genes); o componente up não é detectado (sensibilidade 1; D2-1).

## O que não reproduz

- O critério de validação do plano: o IC 95% de Welch do primário inclui 0. A assinatura **não foi validada** nesta série. Pelo MDE, isso é **"não detectado"**, não evidência de ausência.

## O que não dá para avaliar

- Se o escore reflete expressão por célula, composição celular (perda neuronal, gliose) ou qualidade do RNA. A complexidade de biblioteca difere entre os grupos (D1-2), e não há RIN.
- A direção do componente up (93 dos 110 genes): estimativa pontual negativa, IC de −2,36 a 1,14, puxada por um único doador (sensibilidade 1).
- A separação entre o efeito do grupo e o da idade ou do PMI: não ajustados neste PR (metadados fora do escopo; Emenda 1 revertida). Lote: só "dois pools de 7", sem atribuição.
- Equivalência: o TOST não passou (p = 0,829). Com Δ = 0,8 DP abaixo do MDE (1,703 DP), o teste tem pouco poder com este n, e "nulo forte" não pode ser escrito.
- A comparação com o paper que já usou GSE214373 (PMID 42589231, `exposicao_previa`): o critério e os IDs não estão nos arquivos deste PR, e não houve nova consulta.

## Emenda 1 (2026-12-15) — revertida por decisão do mantenedor

**O que foi.** A emenda (commit `9b20b26`, feito antes do cálculo) trazia para `dados/` o manifesto de amostras da subsérie irmã GSE214374, só com metadados, e trocava a sensibilidade 3 por escore ~ grupo + sexo + idade. O motivo era o erro de fato descrito em "Desenho e unidade": idade e PMI existem no GEO, só que em outra subsérie. O resultado foi calculado no commit `1d56992`.

**Por que foi revertida.** A sessão que construiu o PR objetou no próprio PR (#44, comentário de 2026-12-15 03:09 UTC) por dois motivos. Primeiro, as instruções do PR deixavam os arquivos de GSE214374/GSE214376 para outros PRs; a skill do censo diz o mesmo: "Download de dados só no PR do dataset". Segundo, o ajuste só por sexo já era conhecido quando a covariável foi trocada. A revisão independente (feita por IA, não humana) confirmou que os números conferiam e que a ordem dos commits estava correta, mas deixou a decisão para o mantenedor. **O mantenedor decidiu reverter (2026-12-15).**

**Estado atual.**

- O manifesto saiu de `dados/`.
- A sensibilidade 3 voltou a ser grupo + sexo, como na primeira versão.
- Nenhum número de idade ou PMI do manifesto de GSE214374 fica neste relatório. As idades médias citadas em "Limites" (70,4 e 83,7) vêm do texto do desenho da própria GSE214373.
- O ajuste por idade fica só no histórico do git e **não** é resultado deste PR.
- Idade e PMI entram no PR do GSE214374, onde o manifesto pertence.

## Desvios do plano (declarados)

1. **Mapeamento símbolo → Ensembl (2026-12-15).** O plano não fixa como ligar o símbolo da assinatura (GPL14951) ao ID Ensembl da matriz. A regra foi escrita em `MAPEAMENTO.md` e commitada antes de qualquer escore: NCBI Gene `Homo_sapiens.gene_info.gz`; símbolo exato, ou sinônimo único; contagens somadas por gene. O NCBI atualiza o arquivo todo dia; a versão usada está fixada pelo sha256 no manifesto.
2. **Software (2026-12-15).** scipy e statsmodels (versões fixadas em `requirements.txt`) vieram do `.venv`, criado com `make install` após aprovação explícita do usuário em 2026-12-15. Na sessão de verificação, o `.venv` foi recriado com `make install` sob autorização escrita do usuário, dada na própria sessão (2026-12-15). Nenhum outro pacote foi instalado. O teste confere Welch, MDE e permutação por uma segunda implementação (numpy e biblioteca padrão, `GSE124571/scripts/estat.py`, só lida).
3. **Sensibilidade 3 (2026-12-15).** O plano previa ajuste por "idade, sexo, região" se houvesse metadado. Nesta série, só o sexo existe por amostra, então o ajuste é só por sexo. Idade e PMI existem no manifesto de GSE214374, fora do escopo deste PR por decisão do mantenedor (Emenda 1, revertida).
4. **Caminho da assinatura (2026-12-15).** O plano cita `GSE124571/assinatura_trafego_vesicular.tsv`. O script lê a cópia `resultados/assinatura_congelada.tsv` e confere os dois caminhos: mesmo sha256 `bb76a19…`.
5. **`teto_de_evidencia` em `IMPACTO.md` (2026-12-15).** O plano manda registrar `teto_de_evidencia` em `IMPACTO.md`, mas o protocolo (§8) proíbe o PR de dataset de tocar esse arquivo, e o protocolo prevalece. O registro fica em `ACHADOS.md` (TE-1, candidato) e vai para `IMPACTO.md` no PR de consolidação.
6. **Estatística da permutação (2026-12-15).** O plano pede o p de permutação exata sem fixar a estatística; a implementação usou a diferença de médias. Ver Desfecho primário.
7. **Código × `MAPEAMENTO.md` (2026-12-15, revisão independente por IA).** A primeira versão aceitava qualquer `Ensembl:` de `dbXrefs`; agora aceita só `Ensembl:ENSG`, como diz o `MAPEAMENTO.md`. O resultado não muda. Nenhum símbolo exato da assinatura tem mais de um GeneID (`simbolo_com_mais_de_um_geneid` vazio em `resultados.json`), então a soma de GeneIDs nunca foi usada.
8. **Rótulos da família e das sensibilidades (2026-12-15).** A família BH leva o rótulo `extensao`, o mesmo do primário. As sensibilidades ficam fora da família e, pelo protocolo (§3, regra 4), são descritivas e sem FDR: levam `descritivo`. As versões dos commits `00b9955` e `1d56992` usavam `descritivo` na família e não davam rótulo às sensibilidades; a do commit `a398c73` usava `extensao` nas sensibilidades. O relatório do PR 1 usa `descritivo` para a família. A harmonização entre os PRs fica para o PR de consolidação.

## Limites

- **Assinatura derivada de uma única série** (GSE124571, 10 × 10, critério recomputado no PR 1, não o do artigo). **90 dos 111 genes vêm do termo GO "exossomo extracelular"**, uma anotação muito ampla. O escore mede sobretudo um conjunto heterogêneo de genes e não "tráfego vesicular" em sentido estrito.
- **Tecido e plataforma diferentes:** GSE124571 usa microarray WG-DASL em RNA de córtex frontal; GSE214373 usa RNA-seq total no giro frontal superior (National Prion Clinic e Queen Square Brain Bank, segundo a série). Controles diferentes: aqui são indivíduos com patologia de Alzheimer de baixo grau ou envelhecimento patológico, segundo o texto da série; esse texto descreve um desenho de 10 + 10 que não é o desta subsérie (D1-1).
- n = 5 × 9: MDE de 1,7 DP; só efeitos muito grandes seriam detectáveis. A estimativa pontual é imprecisa (IC de −0,04 a 1,76).
- **Idade e PMI não ajustados.** Não existem nesta série. O texto do desenho dá idade média de 70,4 anos nos sCJD e de 83,7 nos controles, mas para um desenho de 10 + 10 que não é o desta subsérie (D1-1). Se valer para estes doadores, a idade estaria confundida com o grupo.
- **Nada aqui é causal, mecanístico ou clínico.** O escore não é marcador, não indica mediação e não orienta diagnóstico nem tratamento.
