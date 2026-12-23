# Emendas ao pré-registro

O `PRE_REGISTRO.md` congelado no commit d241bc1 (SHA-256 ae2bd118…c739a8f) não foi alterado. Os desvios e correções ficam aqui, datados, com o que eu já tinha visto quando decidi.

## Emenda 1 — 21/12/2026: posições GRCh37

- **O que aconteceu:** no arquivo harmonizado do Catalog para a sCJD (`.h.tsv.gz`), a coluna `base_pair_location` já está em GRCh38. A harmonização usou essa coluna como `pos37`, então as posições e as regiões excluídas (MHC, 8p23.1, MAPT, APOE) estavam deslocadas.
- **Correção:** `scripts/posicoes_grch37.py` recupera a posição GRCh37 casando cada linha com o arquivo original GRCh37 do Catalog (`GCST90001389_buildGRCh37.tsv.gz`, MD5 071790d8…bf53, o mesmo do repositório) por cromossomo, alelos, p e beta. Confere que rs11586493 cai em 180.961.245.
- **O que eu já tinha visto:** nada do FDR condicional. A correção foi feita antes de montar a referência de LD. A checagem de sobreposição foi refeita: os r mudaram só na quarta casa (tabela em `sobreposicao.md`).

## Emenda 2 — 21/12/2026: duas falhas do estimador de condFDR

Os limiares, as doenças, as regiões e os controles não mudaram. Mudou a implementação do estimador em duas células da grade onde a fórmula não tinha dados.

1. **Células sem variantes podadas (C = 0).** Na primeira rodada, quando nenhuma variante mantida pela poda tinha p ≤ p_i e q ≤ q_i, a estimativa virava 1. Com isso nem PRNP (p = 1,6×10⁻¹⁵) nem STX6 passavam em nenhuma doença, o que é impossível: quando q não informa nada, o condFDR deve se aproximar do FDR comum, e esses loci passam no FDR comum. **Correção:** usar max(C, 1), o que equivale a contar a própria variante.
2. **Estratos de q sem variantes (Nq = 0) ou com poucas.** Na segunda rodada, variantes do APOE com p da sCJD entre 0,04 e 0,7 receberam condFDR = 0, porque o APOE fica fora do ajuste e o estrato de q extremo ficou vazio (a fórmula dá p·0/1). A altura, o controle negativo, também produziu candidatos só em estratos de q extremamente pequenos. **Correção:** estratos de q com menos de 100 variantes podadas usam a estimativa do estrato mais extremo que ainda tem 100 (`MIN_ESTRATO`).

**O que eu já tinha visto quando decidi:** as contagens de loci da primeira e da segunda rodada, os loci do APOE e os loci da altura. O valor 100 foi escolhido por mim depois de ver isso, então é uma decisão pós-hoc. Por isso o critério de especificidade continua sendo o pré-registrado: a altura e o nulo por permutação rodam com o mesmo estimador corrigido, e um candidato só conta se o número de candidatos da doença ficar acima do que a altura e a permutação produzem.
