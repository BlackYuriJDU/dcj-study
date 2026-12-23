# Harmonização e sobreposição de amostras (etapas 1 e 2)

20/12/2026. **Ver a emenda 1 em `EMENDAS.md`:** as posições usadas aqui eram GRCh38; foram corrigidas para GRCh37 e a sobreposição foi recalculada (`sobreposicao.md`), com mudança só na quarta casa. Segue o `PRE_REGISTRO.md` (congelado no commit d241bc1, SHA-256 ae2bd118…c739a8f), escrito antes de baixar os sumários secundários. Nenhum condFDR foi calculado nesta etapa.

## Entradas

Oito arquivos do FTP do GWAS Catalog; MD5 conferido contra o `md5sum.txt` do Catalog quando existe (sCJD, Parkinson, ELA, DLB, MSA). PSP e altura: integridade do gzip conferida; Kunkle (Alzheimer) é texto sem MD5 publicado. SHA-256 de todos em `sha256_entradas.txt`.

## Harmonização (`scripts/harmoniza.py`)

- sCJD: 6.300.402 variantes lidas; saem 313.974 com frequência < 1%, 91.466 palindrômicas ambíguas e 4 rsIDs duplicados; ficam 5.894.954.
- Variantes casadas com a sCJD: Alzheimer 5.844.413; Parkinson 5.892.556; ELA 5.837.894; PSP 5.849.330; DLB 5.221.599; MSA 5.131.911; altura 2.052.100.
- A altura (Yengo 2018) só tem ~2,3 milhões de variantes (painel HapMap). Isso não muda o controle negativo, mas o conjunto de variantes é menor e fica anotado.
- Alelos incompatíveis: no máximo 158 por arquivo (Alzheimer). Contagens completas em `contagens.txt`.

## Conferência de orientação

No STX6 (rs11586493, rs1411478, rs3747957) a direção do efeito na sCJD (z ≈ −5,8 para o alelo A do rs11586493) se repete na PSP espanhola e portuguesa de Garcia-Gonzalez 2025 (z ≈ −2,4; p ≈ 0,017) e no Alzheimer de Kunkle 2019 (z ≈ −2,3; p ≈ 0,022). Parkinson, ELA, DLB e MSA não mostram sinal ali (p > 0,3).

Isso é só uma conferência de que a orientação dos alelos está certa. A PSP de Garcia-Gonzalez não entrou na conferência anterior do repositório (Höglinger, Farrell, Wang), então é uma coorte a mais com a mesma direção; ainda não é resultado da análise pré-registrada.

## Sobreposição de amostras (`scripts/sobreposicao.py`)

Correlação dos z entre variantes com p > 0,1 nas duas doenças, fora de MHC, 8p23.1, MAPT e APOE; erro-padrão por jackknife de 200 blocos.

| Doença | Variantes nulas | r | EP | Marcada (\|r\| > 0,05) |
|---|---|---|---|---|
| Alzheimer | 4.538.893 | +0,0160 | 0,0039 | não |
| ELA | 4.526.972 | +0,0119 | 0,0038 | não |
| PSP | 4.616.695 | +0,0097 | 0,0037 | não |
| Altura | 1.084.801 | +0,0049 | 0,0043 | não |
| Parkinson | 4.601.476 | +0,0021 | 0,0039 | não |
| DLB | 4.127.948 | −0,0002 | 0,0034 | não |
| MSA | 4.028.197 | −0,0034 | 0,0037 | não |

Nenhuma dupla passa do limiar pré-registrado, então a análise principal segue sem descorrelação. Alzheimer e ELA têm r pequeno mas diferente de zero (cerca de 4 e 3 erros-padrão); isso pode ser sobreposição leve de controles ou correlação genética que vaza para variantes com p > 0,1. Fica como sensibilidade: rodar essas duas também com z descorrelacionado.

## Próximo passo

Etapa 3 do pré-registro: montar a referência de LD do 1000 Genomes europeu e calcular condFDR e conjFDR, com a altura e a permutação como controles.
