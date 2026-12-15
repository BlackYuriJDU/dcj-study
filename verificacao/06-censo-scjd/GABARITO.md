# Gabarito: Censo Público da sCJD (pacote 06)

Escrito antes da conferência, a partir dos arquivos versionados do censo (`research/censo/*/resultados/resultados.json`). `tests/test_censo_sintese.py::test_gabarito_bate_com_os_resultados` confere cada número abaixo contra esses arquivos. Não abra antes de receber as respostas.

Tolerâncias: diferenças, IC, d, MDE e coeficientes até ±0,002; p e q até ±0,001 em valor absoluto; contagens de genes, núcleos, doadores e permutações exatas. Valores com ponto decimal, como numa saída de código.

## A. GSE124571 e GSE90977

- Réplica técnica: `GSM3536990`, réplica de `GSM3536981`; fica fora. 10 sCJD × 10 controles.
- VPS35 (sonda única ILMN_1761721): Δ = -0.685 log2, IC 95% [-1.246; -0.124], p = 0.0195; d = -1.147; MDE = 1.325 DP = 0.792 log2.
- VPS26A: Δ = 0.057, IC 95% [-0.117; 0.230], p = 0.4993, q (BH, 2 testes) = 0.4993.
- VPS29: Δ = -0.313, IC 95% [-0.731; 0.105], p = 0.1294, q (BH, 2 testes) = 0.2588.
- GSE90977: *Mus musculus* (taxid 10090) nas 16 amostras, no SOFT e no MINiML. Fora de um censo de sCJD humana.

## B. GSE214373

- 14 doadores: 5 sCJD, 9 controles. Ausente: FLJ20489 (1 de 111). Via sinônimo único: 10 (C5orf32, D4S234E, GPR56, HIST1H2BD, M6PRBP1, PGCP, PHB, RAB7L1, SLC9A3R1, VIL2). Variância zero: nenhum. Usados: 93 up e 17 down.
- Escore, sCJD − controle: Δ = 0.857, IC 95% [-0.044; 1.759], p (Welch) = 0.0589; permutação exata p = 0.0195 (2002 divisões); d = 1.440; MDE = 1.703 DP.
- Leitura esperada: não detectado pelo IC de Welch; o n não permite concluir ausência de efeito.

## C. GSE214374

- 44717 núcleos nos 26 doadores (de 786 a 3797 por doador). O poço dos metadados por núcleo diverge do `Well location` do manifesto em 23 dos 26 doadores.
- Genes: os mesmos do item B (ausente FLJ20489; 93 up e 17 down).
- Escore, sCJD − controle (20 post-mortem): Δ = 0.720, IC 95% [0.137; 1.303], p (Welch) = 0.0190; permutação exata p = 0.0148 (184756 divisões); d = 1.186; MDE = 1.325 DP.
- Família, endossomo (9 up / 5 down): Δ = 0.406, IC 95% [-0.257; 1.069], p = 0.2140, q = 0.2140.
- Família, lisossomo (17 up / 3 down): Δ = 1.420, IC 95% [0.674; 2.166], p = 0.0010, q = 0.0029.
- Família, exossomo_extracelular (79 up / 11 down): Δ = 0.702, IC 95% [0.104; 1.301], p = 0.0248, q = 0.0371.
- Escore ~ grupo + sexo + idade: coeficiente do grupo 0.501, IC 95% [-0.316; 1.318], p = 0.2119, gl = 16.
- Sexo: o doador 56943 (declarado M) tem XIST e genes do Y em nível intermediário.
- Leitura esperada: o escore é maior em sCJD no modelo sem covariáveis, mas não com idade e sexo. 14 dos 20 doadores post-mortem são os de GSE214373, então isto não é replicação independente.
